# #!/usr/bin/env bash
# set -euo pipefail

# if [[ $# -ne 4 ]]; then
#     echo "Usage: $0 genome.fa reads.txt|reads.fa|reads.fq unique_hits.tsv multi_hits.tsv" >&2
#     exit 1
# fi

# fasta="$1"
# reads_file="$2"
# unique_out="$3"
# multi_out="$4"

# if [[ ! -f "$fasta" ]]; then
#     echo "Error: genome FASTA not found: $fasta" >&2
#     exit 1
# fi

# if [[ ! -f "$reads_file" ]]; then
#     echo "Error: reads file not found: $reads_file" >&2
#     exit 1
# fi

# reverse_complement() {
#     local seq="$1"
#     printf '%s' "$seq" | tr 'ACGTNacgtn' 'TGCANtgcan' | rev
# }

# search_orientation() {
#     local strand="$1"
#     local query_seq="$2"
#     local max_hits="$3"
#     local tmp_out="$4"
#     local fasta_path="$5"
#     local query_len=${#query_seq}

#     if [[ "$max_hits" -le 0 ]]; then
#         echo 0
#         return
#     fi

#     awk \
#         -v strand="$strand" \
#         -v q="$query_seq" \
#         -v m="$query_len" \
#         -v max_hits="$max_hits" \
#         -v out="$tmp_out" '
#     BEGIN {
#         OFS = "\t"
#         hits = 0
#     }

#     function add_hit(chr, gstart) {
#         print strand, chr, gstart, gstart + m - 1 >> out
#         hits++
#         if (hits >= max_hits) {
#             exit
#         }
#     }

#     function search_chunk(chr, chunk, chunk_start, min_start,    off, p, gstart) {
#         off = 0
#         while (hits < max_hits) {
#             p = index(substr(chunk, off + 1), q)
#             if (p == 0) {
#                 break
#             }

#             gstart = chunk_start + off + p - 1
#             if (gstart >= min_start) {
#                 add_hit(chr, gstart)
#             }

#             off += p
#         }
#     }

#     $0 ~ /^>/ {
#         split(substr($0, 2), a, /[ \t]/)
#         chr = a[1]
#         chr_pos = 0
#         tail = ""
#         next
#     }

#     {
#         gsub(/[[:space:]]/, "", $0)
#         if ($0 == "") {
#             next
#         }

#         line = toupper($0)
#         tail_len = length(tail)
#         chunk = tail line

#         chunk_start = chr_pos - tail_len + 1
#         if (chunk_start < 1) {
#             chunk_start = 1
#         }

#         min_start = chr_pos - tail_len + 1
#         if (min_start < 1) {
#             min_start = 1
#         }

#         search_chunk(chr, chunk, chunk_start, min_start)
#         chr_pos += length(line)

#         if (m > 1) {
#             if (length(chunk) >= m - 1) {
#                 tail = substr(chunk, length(chunk) - (m - 1) + 1)
#             } else {
#                 tail = chunk
#             }
#         } else {
#             tail = ""
#         }
#     }

#     END {
#         print hits
#     }
#     ' "$fasta_path"
# }

# process_read_record() {
#     local read_id="$1"
#     local read_seq_raw="$2"
#     local unique_path="$3"
#     local multi_path="$4"
#     local fasta_path="$5"
#     local tmp_hits="$6"

#     : > "$tmp_hits"

#     local read_seq
#     read_seq="$(printf '%s' "$read_seq_raw" | tr '[:lower:]' '[:upper:]')"

#     if [[ -z "$read_seq" ]]; then
#         echo "[WARN] skipping empty read: $read_id" >&2
#         return 0
#     fi

#     if [[ ! "$read_seq" =~ ^[ACGTN]+$ ]]; then
#         echo "[WARN] skipping invalid read $read_id (only A/C/G/T/N allowed)" >&2
#         return 0
#     fi

#     local forward_hits=0
#     local rc_hits=0
#     local total_hits=0
#     local rc_seq=""

#     echo "[INFO] searching read: $read_id" >&2
#     forward_hits="$(search_orientation "+" "$read_seq" 2 "$tmp_hits" "$fasta_path")"
#     total_hits="$forward_hits"

#     if [[ "$forward_hits" -lt 2 ]]; then
#         rc_seq="$(reverse_complement "$read_seq")"
#         if [[ "$rc_seq" != "$read_seq" ]]; then
#             rc_hits="$(search_orientation "-" "$rc_seq" $((2 - forward_hits)) "$tmp_hits" "$fasta_path")"
#             total_hits=$((forward_hits + rc_hits))
#         fi
#     fi

#     if [[ "$total_hits" -eq 1 ]]; then
#         awk -v rid="$read_id" 'BEGIN { OFS = "\t" } { print rid, $1, $2, $3, $4, 1 }' "$tmp_hits" >> "$unique_path"
#     elif [[ "$total_hits" -eq 2 ]]; then
#         awk -v rid="$read_id" 'BEGIN { OFS = "\t" } { print rid, $1, $2, $3, $4 }' "$tmp_hits" >> "$multi_path"
#     fi

#     echo "[INFO] done read: $read_id hits=$total_hits" >&2
# }

# emit_reads() {
#     local first_nonempty
#     first_nonempty="$(grep -m1 -v '^[[:space:]]*$' "$reads_file" || true)"

#     if [[ -z "$first_nonempty" ]]; then
#         return
#     fi

#     case "$first_nonempty" in
#         '>'*)
#             awk '
#             BEGIN {
#                 id = ""
#                 seq = ""
#             }
#             /^>/ {
#                 if (id != "") {
#                     printf "%s\t%s\n", id, toupper(seq)
#                 }
#                 id = substr($0, 2)
#                 sub(/[ \t].*/, "", id)
#                 seq = ""
#                 next
#             }
#             {
#                 gsub(/[[:space:]]/, "", $0)
#                 if ($0 != "") {
#                     seq = seq $0
#                 }
#             }
#             END {
#                 if (id != "") {
#                     printf "%s\t%s\n", id, toupper(seq)
#                 }
#             }
#             ' "$reads_file"
#             ;;
#         '@'*)
#             awk '
#             NR % 4 == 1 {
#                 id = substr($0, 2)
#                 sub(/[ \t].*/, "", id)
#             }
#             NR % 4 == 2 {
#                 gsub(/[[:space:]]/, "", $0)
#                 printf "%s\t%s\n", id, toupper($0)
#             }
#             ' "$reads_file"
#             ;;
#         *)
#             awk '
#             BEGIN {
#                 idx = 0
#             }
#             {
#                 gsub(/[[:space:]]/, "", $0)
#                 if ($0 != "") {
#                     idx++
#                     printf "read_%d\t%s\n", idx, toupper($0)
#                 }
#             }
#             ' "$reads_file"
#             ;;
#     esac
# }

# printf 'read_id\tstrand\tchr\tstart\tend\tN_hits\n' > "$unique_out"
# printf 'read_id\tstrand\tchr\tstart\tend\n' > "$multi_out"

# tmpdir="$(mktemp -d)"
# cleanup() {
#     rm -rf "$tmpdir"
# }
# trap cleanup EXIT

# processed=0

# while IFS=$'\t' read -r read_id read_seq; do
#     process_read_record "$read_id" "$read_seq" "$unique_out" "$multi_out" "$fasta" "$tmpdir/hits.tsv"
#     processed=$((processed + 1))
# done < <(emit_reads)

# echo "[INFO] done: processed=$processed unique_out=$unique_out multi_out=$multi_out" >&2
