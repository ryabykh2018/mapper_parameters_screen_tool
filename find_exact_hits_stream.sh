# #!/usr/bin/env bash
# set -euo pipefail

# if [[ $# -ne 3 ]]; then
#     echo "Usage: $0 genome.fa READ_SEQUENCE output.tsv"
#     exit 1
# fi

# fasta="$1"
# read_seq="$(printf '%s' "$2" | tr '[:lower:]' '[:upper:]')"
# outfile="$3"
# read_len=${#read_seq}

# if [[ ! "$read_seq" =~ ^[ACGTN]+$ ]]; then
#     echo "Error: read sequence must contain only A/C/G/T/N"
#     exit 1
# fi

# awk -v q="$read_seq" -v m="$read_len" -v out="$outfile" '
# BEGIN {
#     OFS = "\t"
#     print "chr","start","end","matched_seq" > out
# }

# function search_chunk(chr, chunk, chunk_start, min_start,    off, p, gstart) {
#     off = 0
#     while (1) {
#         p = index(substr(chunk, off + 1), q)
#         if (p == 0) break

#         gstart = chunk_start + off + p - 1

#         if (gstart >= min_start) {
#             print chr, gstart, gstart + m - 1, q >> out
#         }

#         off += p
#     }
# }

# $0 ~ /^>/ {
#     split(substr($0, 2), a, /[ \t]/)
#     chr = a[1]

#     print "[INFO] searching in chromosome: " chr

#     chr_pos = 0
#     tail = ""
#     next
# }

# {
#     gsub(/[[:space:]]/, "", $0)
#     if ($0 == "") next

#     line = toupper($0)

#     tail_len = length(tail)
#     chunk = tail line

#     chunk_start = chr_pos - tail_len + 1
#     if (chunk_start < 1) chunk_start = 1

#     min_start = chr_pos - tail_len + 1
#     if (min_start < 1) min_start = 1

#     search_chunk(chr, chunk, chunk_start, min_start)

#     chr_pos += length(line)

#     if (m > 1) {
#         if (length(chunk) >= m - 1) {
#             tail = substr(chunk, length(chunk) - (m - 1) + 1)
#         } else {
#             tail = chunk
#         }
#     } else {
#         tail = ""
#     }
# }
# ' "$fasta"