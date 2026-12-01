#!/bin/bash
set -euo pipefail

usage() {
  echo "Usage: $0 -f <fastq_list> -r <star_index> -t <threads> -o <output_path> -b <star_path>"
  echo ""
  echo "Required:"
  echo "  -f   Comma-separated FASTQ list (absolute paths)"
  echo "  -r   STAR index basename"
  echo "  -t   Threads"
  echo "  -o   Output directory"
  echo "  -b   STAR installation path"
  echo ""
  exit 1
}

# ==========================================
# Parameter ranges  (UNCHANGED)
# ==========================================
# SCORE_GAP="-10 -5 0 5 10"
# SCORE_GAP_NONCAN=" -16 -12 -8 -4 0"
# SCORE_GAP_GCAG="-8 -6 -4 -2 0"
# SCORE_GAP_ATAC="-16 -12 -8 -4 0"
# SCORE_DEL_OPEN="-4 -3 -2 -1 0"
# SCORE_INS_OPEN="-4 -3 -2 -1 0"
# SCORE_STITCH_SJSHIFT="-4 -2 1 3 5"
# SEED_SEARCH_START_LMAX="25 37.5 50 62.5 75"
# SEED_SEARCH_START_LMAX_OVER_LREAD="0.5 0.75 1.0 1.25 1.5"
# SEED_PER_READ_NMAX="500 750 1000 1250 1500"
# SEED_PER_WINDOW_NMAX="25 37.5 50 62.5 75"
# SEED_SPLIT_MIN="6 9 12 15 18"
# WIN_ANCHOR_DIST_NBINS="4 6 9 11 13"
# OUT_FILTER_SCORE_MIN="0 5" #"-5 -2.5 0 2.5 5"
ALIGN_ENDS_TYPE_VALUES=("EndToEnd" "Local")
OUT_FILTER_SCORE_MIN_OVER_LREAD_VALUES=("0.50" "0.55" "0.60" "0.66" "0.70")
SEED_MAP_MIN_VALUES=("__NO_SEED_MAP_MIN__" "8" "10" "12" "16" "17" "18" "19")

# ==========================================
# Fixed parameters agreed for this sweep
# ==========================================
# alignIntronMin is fixed at 20 for all runs.
# To make a quasi-unspliced mode, alignIntronMax must be < 20.
COMMON_FIXED_PARAMS=(
  "--outSAMtype" "BAM" "Unsorted"
  "--outSAMstrandField" "None"
  "--outSAMattributes" "NM"
  "--outSAMunmapped" "Within"
  "--outSAMmultNmax" "10"
  "--outFilterMultimapNmax" "100"
  "--outReadsUnmapped" "None"
  "--outMultimapperOrder" "Old_2.4"
  "--alignIntronMin" "20"
)

# ==========================================
# Argument parsing
# ==========================================
INPUT_FASTQS=""
REFERENCE=""
THREADS=""
OUTPUT_PATH=""
STAR=""
N_READS_INPUT=""
WORK_DIR=""

while [[ $# -gt 0 ]]; do
  case "$1" in
    -f) INPUT_FASTQS="$2"; shift 2 ;;
    -r) REFERENCE="$2"; shift 2 ;;
    -t) THREADS="$2"; shift 2 ;;
    -o) OUTPUT_PATH="$2"; shift 2 ;;
    -b) STAR="$2"; shift 2 ;;
    -n) N_READS_INPUT="$2"; shift 2 ;;
    -w) WORK_DIR="$2"; shift 2 ;;
    *) echo "Invalid option: -$OPTARG" >&2; exit 1 ;;
  esac
done

# ==========================================
# Validate required arguments
# ==========================================
[[ -z "${INPUT_FASTQS:-}" ]] && { echo "Error: -f is required"; usage; }
[[ -z "${REFERENCE:-}" ]]    && { echo "Error: -r is required"; usage; }
[[ -z "${THREADS:-}" ]]      && { echo "Error: -t is required"; usage; }
[[ -z "${OUTPUT_PATH:-}" ]]  && { echo "Error: -o is required"; usage; }
[[ -z "${STAR:-}" ]]         && { echo "Error: -b is required"; usage; }
[[ ! -x "${STAR}/STAR" ]]    && { echo "Error: STAR executable not found: ${STAR}/STAR" >&2; exit 1; }
[[ ! -d "${REFERENCE}" ]]    && { echo "Error: STAR genomeDir not found: ${REFERENCE}" >&2; exit 1; }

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
    MODES=("quasi_unspliced" "spliced")
  else
    MODES=("dna_quasi_unspliced")
  fi

  for MODE in "${MODES[@]}"; do
    for ALIGN_ENDS_TYPE in "${ALIGN_ENDS_TYPE_VALUES[@]}"; do
      for OUT_FILTER_SCORE_MIN_OVER_LREAD in "${OUT_FILTER_SCORE_MIN_OVER_LREAD_VALUES[@]}"; do
        for SEED_MAP_MIN in "${SEED_MAP_MIN_VALUES[@]}"; do

        STAR_PARAMS=(
            "${COMMON_FIXED_PARAMS[@]}"
            "--alignEndsType" "${ALIGN_ENDS_TYPE}"
            "--outFilterScoreMinOverLread" "${OUT_FILTER_SCORE_MIN_OVER_LREAD}"
          )
        
        if [[ "${SEED_MAP_MIN}" != "__NO_SEED_MAP_MIN__" ]]; then
          STAR_PARAMS+=("--seedMapMin" "${SEED_MAP_MIN}")
        fi

        case "$MODE" in
          quasi_unspliced|dna_quasi_unspliced)
            STAR_PARAMS+=("--alignIntronMax" "19")
            ;;
          spliced)
            :
            ;;
          *)
            echo "Error: unknown mode $MODE" >&2
            exit 1
            ;;
        esac

        STAR_PARAMS_STR="${STAR_PARAMS[*]}"

        MAKE_DIR="${OUTPUT_PATH}/${PART}_star_${i}"
        mkdir -p "${MAKE_DIR}"

        if [[ -n "${WORK_DIR:-}" ]]; then
          echo -e "${PART}_star_${i}\t${STAR_PARAMS_STR}" >> "${WORK_DIR}/parameters_star.log"
        fi

        i=$((i + 1))

        OUTPUT_PREFIX="${MAKE_DIR}/output_"
        OUTPUT_BAM="${OUTPUT_PREFIX}Aligned.out.bam"
        SORTED_BAM="${MAKE_DIR}/output_sorted.bam"
        LOG_FILE="${MAKE_DIR}/alignment.log"

        echo "Running STAR with params: ${STAR_PARAMS_STR}" | tee -a "${LOG_FILE}"

        if ! "$STAR/STAR" \
              --genomeDir "$REFERENCE" \
              --readFilesIn "$INPUT_FASTQ" \
              --runThreadN "$THREADS" \
              --outFileNamePrefix "$OUTPUT_PREFIX" \
              "${STAR_PARAMS[@]}" \
              >> "$LOG_FILE" 2>&1; then
          echo "Error: STAR failed for $INPUT_FASTQ with params: $STAR_PARAMS_STR" | tee -a "$LOG_FILE" >&2
          exit 1
        fi

        if [[ ! -f "${OUTPUT_BAM}" ]]; then
          echo "Error: BAM not created: ${OUTPUT_BAM}" | tee -a "${LOG_FILE}" >&2
          exit 1
        fi

        if ! samtools sort -n "${OUTPUT_BAM}" -o "${SORTED_BAM}" >> "${LOG_FILE}" 2>&1; then
          echo "Error: samtools sort failed for ${OUTPUT_BAM}" | tee -a "${LOG_FILE}" >&2
          exit 1
        fi  

        if [[ ! -f "${SORTED_BAM}" ]]; then
          echo "Error: Sorted BAM not created: ${SORTED_BAM}" | tee -a "${LOG_FILE}" >&2
          exit 1
        fi

        if [[ -n "${N_READS_INPUT:-}" ]]; then
          UNIQUE_READS="$(samtools view "${SORTED_BAM}" | cut -f1 | sort | uniq | wc -l)"
          if [[ "${UNIQUE_READS}" -ne "${N_READS_INPUT}" ]]; then
            echo "Error: The number of unique reads does not match N_READS_INPUT (${N_READS_INPUT}). Found: ${UNIQUE_READS}" | tee -a "${LOG_FILE}" >&2
            exit 1
          fi
        fi

        done
      done
    done
  done
done

echo "Script completed successfully."

