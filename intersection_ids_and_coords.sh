# awk -F'\t' '
# BEGIN{
#     OFS="\t"
#     print "read_id","rna_chr","rna_start","rna_end","rna_strand" \
#         > "same_id_same_coords.tsv"
#     print "read_id","file1_rna_chr","file1_rna_start","file1_rna_end","file1_rna_strand", \
#           "file2_rna_chr","file2_rna_start","file2_rna_end","file2_rna_strand" \
#         > "same_id_diff_coords.tsv"
#     print "read_id","source","rna_chr","rna_start","rna_end","rna_strand" \
#         > "id_unique_to_one_file.tsv"
# }
# NR==FNR && FNR>1 {
#     if ($3!="*") {
#         id=$1
#         coord=$3 OFS $4 OFS $5 OFS $6
#         a[id]=coord
#     }
#     next
# }
# FNR>1 {
#     if ($3!="*") {
#         id=$1
#         coord=$3 OFS $4 OFS $5 OFS $6
#         b[id]=coord
#     }
# }
# END{
#     for (id in a) {
#         if (id in b) {
#             if (a[id]==b[id]) {
#                 print id, a[id] >> "same_id_same_coords.tsv"
#             } else {
#                 print id, a[id], b[id] >> "same_id_diff_coords.tsv"
#             }
#         } else {
#             print id, "file1", a[id] >> "id_unique_to_one_file.tsv"
#         }
#     }
#     for (id in b) {
#         if (!(id in a)) {
#             print id, "file2", b[id] >> "id_unique_to_one_file.tsv"
#         }
#     }
# }
# ' /mnt/scratch/rnachrom/ryabykh2018/grid_pig/bwa_full_params/rna_bwa_537_bwa_mem_Y_k17_T10_L5_W1/raw_contacts_Unique_RNA.tab.rc /mnt/scratch/rnachrom/ryabykh2018/grid_pig/bwa_full_params/raw_contacts/rna_bwa_537/raw_contacts_Unique_RNA.tab.rc
# # ' /mnt/scratch/rnachrom/ryabykh2018/grid_pig/bwa_full_params/filtered_contacts/rna_bwa_393/filtered_raw_contacts_Unique_RNA.tab.rc /mnt/scratch/rnachrom/ryabykh2018/grid_pig/bwa_full_params/filtered_contacts/rna_bwa_441/filtered_raw_contacts_Unique_RNA.tab.rc