import sys
import os
import pysam
import pandas as pd
import argparse

from functions import (
    get_read_length_from_cigar, getListFromCigar,
    getStartingMismatch, getClosingMismatch,
    checkNoRepeatsASvsXS, sort_alignments,
    select_valid_reads, select_valid_alignments,
    valid_tail
)

parser = argparse.ArgumentParser(
    prog='bam_analysis.py',
    description='Analyze BAM file and extract filtered alignment info.',
    epilog='Author: E. Bonomi'
)

parser.add_argument('-i', '--input', required=True, help='Path to input BAM file')
parser.add_argument('-o', '--output-dir', required=True, help='Directory to store output BED and TSV files')
parser.add_argument('-c', '--chr-oligo', required=False, default=None,
                    help='Chromosome where the oligo is expected to bind (optional)')
parser.add_argument('-cv', '--chr-on-vector', required=False, default=None,
                    help='Chromosome that can be included in the vector (optional)')
parser.add_argument('-sm', '--starting_matches', type=int, default= 20,
                    help='Minimum number of matching bases required at the start of the first R1 alignment (default: 20)')

args = parser.parse_args()
filename = args.input
bed_dir = args.output_dir
chr_oligo = args.chr_oligo
chr_on_vector = args.chr_on_vector
starting_matches = args.starting_matches

if chr_oligo=="None":
    chr_oligo=None
if chr_on_vector=="None":
    chr_on_vector=None
if starting_matches=="None":
    starting_matches=None

os.makedirs(bed_dir, exist_ok=True)

bamfile = pysam.AlignmentFile(filename, "rb")
basename = os.path.basename(filename)  # e.g. "bam214.sorted.md.bam"
sample_id = basename.replace(".sorted.md.bam", "") # → bam214
sample_numeric = sample_id.replace("bam", "")

reads1_dict = {}
reads_iter = bamfile.fetch()

for read in reads_iter:
    if read.is_read1 and not read.is_unmapped and not read.is_secondary:
        cigar_list = getListFromCigar(read.cigarstring)
        start_position_M, index_pos = getStartingMismatch(cigar_list) if not read.is_reverse else getClosingMismatch(
            cigar_list)
        index_pos = index_pos if not read.is_reverse else (index_pos - 1)
        end_position_M = start_position_M + cigar_list[index_pos][0]

        read_info = {
            'chr': read.reference_name,
            'start': read.reference_start,
            'end': read.reference_end,
            'strand': '+' if not read.is_reverse else '-',
            'real_len': get_read_length_from_cigar(read),
            'mapped_nt': read.query_alignment_length,
            'cigar': read.cigarstring,
            'is_primary': not (read.is_secondary or read.is_supplementary),
            'start_position_M': start_position_M,
            'end_position_M': end_position_M,
            'delta': checkNoRepeatsASvsXS(read.get_tag('AS'), read.get_tag('XS'))
        }
        reads1_dict.setdefault(read.query_name, []).append(read_info)

reads1_dict_final = {}
n_total_r1 = 0
n_r1_on_chr_oligo = 0
n_valid_tail = 0
n_r1_after_alignment_filter = 0
n_r1_after_read_filter = 0

for read_name, aligns in reads1_dict.items():
    aligns_sorted = sort_alignments(aligns, 'start_position_M')
    n_total_r1 += 1

    if chr_oligo:
        if aligns_sorted[0]['chr'] != chr_oligo or aligns_sorted[0]['start_position_M'] != 0 or aligns_sorted[0]['end_position_M'] < starting_matches:
            continue
        n_r1_on_chr_oligo += 1

    tail_match = valid_tail(aligns_sorted, chr_on_vector) if chr_on_vector else []
    if tail_match:
        tail_match_checked = select_valid_reads(tail_match)
        if tail_match_checked:
            reads1_dict_final[read_name] = tail_match_checked
            n_valid_tail += 1
            continue

    valid = select_valid_alignments(aligns_sorted, 30)
    if not valid:
        continue
    n_r1_after_alignment_filter += 1

    aligns_final = select_valid_reads(valid)
    if aligns_final:
        reads1_dict_final[read_name] = aligns_final
        n_r1_after_read_filter += 1

total_reads = set()
reads1 = set()
reads2 = set()
for read in bamfile.fetch():
    total_reads.add(read.query_name)
    if read.is_read1:
        reads1.add(read.query_name)
    else:
        reads2.add(read.query_name)

with open(f"{bed_dir}/{sample_id}_stats.txt", "w") as log:
    log.write("===== BAM FILTERING STATISTICS =====\n")
    log.write(f"Sample ID: {sample_numeric}\n")
    log.write(f"Number of total mapped reads: {len(total_reads)}\n, R1: {len(reads1)}\n, R2: {len(reads2)}\n")
    log.write("=== R1 ===\n")
    log.write(f"Number of mapped R1 reads (before filtering): {n_total_r1}\n")

    if chr_oligo:
        log.write(f"Reads with first alignment on {chr_oligo}: {n_r1_on_chr_oligo}, {(n_r1_on_chr_oligo/len(total_reads)) * 100:.2f}% of the total \n")

    log.write(f"Reads with 'valid-tail' structure: {n_valid_tail}\n")
    log.write(f"Reads passing select_valid_alignments: {n_r1_after_alignment_filter}\n")
    log.write(f"Reads passing select_valid_reads (final accepted R1): {n_r1_after_read_filter}\n")
    log.write("\n")


summary_rows1 = []
for read_name, aligns in reads1_dict_final.items():
    num_alignments_R1 = len(aligns)
    original_num_alignments_R1 = len(reads1_dict[read_name])
    chr_list_R1 = [align['chr'] for align in aligns]
    aligns_sorted_R1 = sort_alignments(reads1_dict[read_name], 'start_position_M')
    original_chr_list_R1 = [align['chr'] for align in aligns_sorted_R1]
    positions = [align['start'] for align in aligns]
    end_positions = [align['end'] for align in aligns]
    strand = [align['strand'] for align in aligns]
    cigars = [align['cigar'] for align in aligns]

    alignments_on_genome = "_".join([
        ":".join([align['chr'], str(align['start']), str(align['end']), align['strand']])
        for align in aligns
    ])

    alignments_on_read = "_".join([
        ":".join([align['chr'], str(align['start_position_M']), str(align['end_position_M']), align['strand']])
        for align in aligns
    ])

    summary_rows1.append({
        'read_name': read_name,
        'num_alignments': num_alignments_R1,
        'original_num_alignments': original_num_alignments_R1,
        'chr_list': chr_list_R1,
        'original_chr_list': original_chr_list_R1,
        'starting_position': positions,
        'ending_position': end_positions,
        'strand': strand,
        'cigar': cigars,
        'alignments_on_genome': alignments_on_genome,
        'alignments_on_read': alignments_on_read
    })

df_summary1 = pd.DataFrame(summary_rows1)
df_summary1['sample_id'] = sample_id


r1_names = reads1_dict_final.keys()
reads2_dict = {}

for read in bamfile.fetch():
    if read.is_read2 and read.query_name in r1_names and not read.is_unmapped and not read.is_secondary:
        cigar_list = getListFromCigar(read.cigarstring)
        start_position_M, index_pos = getStartingMismatch(
            cigar_list) if not read.is_reverse else getClosingMismatch(cigar_list)
        index_pos = index_pos if not read.is_reverse else (index_pos - 1)
        end_position_M = start_position_M + cigar_list[index_pos][0]

        read_info = {
            'chr': read.reference_name,
            'start': read.reference_start,
            'end': read.reference_end,
            'strand': '+' if not read.is_reverse else '-',
            'real_len': get_read_length_from_cigar(read),
            'mapped_nt': read.query_alignment_length,
            'cigar': read.cigarstring,
            'is_primary': not (read.is_secondary or read.is_supplementary),
            'start_position_M': start_position_M,
            'end_position_M': end_position_M,
            'delta': checkNoRepeatsASvsXS(read.get_tag('AS'), read.get_tag('XS'))
        }
        reads2_dict.setdefault(read.query_name, []).append(read_info)

reads2_dict_final = {}
r2_mates = 0
r2_valid_tail = 0
r2_after_alignment_filter = 0
r2_after_read_filter = 0
for read_name, aligns in reads2_dict.items():
    aligns_sorted = sort_alignments(aligns, 'start_position_M')
    r2_mates += 1

    tail_match = valid_tail(aligns_sorted, chr_on_vector) if chr_on_vector else []
    if tail_match:
        tail_match_checked = select_valid_reads(tail_match)
        if tail_match_checked:
            reads2_dict_final[read_name] = tail_match_checked
            r2_valid_tail += 1
            continue

    valid = select_valid_alignments(aligns_sorted, 30)
    if not valid:
        continue
    r2_after_alignment_filter += 1

    aligns_final = select_valid_reads(valid)
    if aligns_final:
        reads2_dict_final[read_name] = aligns_final
        r2_after_read_filter += 1

with open(f"{bed_dir}/{sample_id}_stats.txt", "a") as log:
    log.write("=== R2 ===\n")
    log.write(f"Mates found for {r2_mates} of {len(r1_names)} filtered R1 reads\n")
    log.write(f"Reads with 'valid-tail' structure: {r2_valid_tail}\n")
    log.write(f"Reads passing select_valid_alignments: {r2_after_alignment_filter}\n")
    log.write(f"Reads passing select_valid_reads (final accepted R2): {r2_after_read_filter}\n")
    log.write("====================================\n")

summary_rows2 = []
for read_name, aligns_final in reads2_dict_final.items():
    num_alignments_R2 = len(aligns_final)
    num_original_alignments_R2 = len(reads2_dict[read_name])

    chr_list_R2 = [align['chr'] for align in aligns_final]
    aligns_sorted = sort_alignments(reads2_dict[read_name], 'start_position_M')
    original_chr_list_R2 = [align['chr'] for align in aligns_sorted]
    positions = [align['start'] for align in aligns_final]
    end_positions = [align['end'] for align in aligns_final]
    strands = [align['strand'] for align in aligns_final]
    cigars = [align['cigar'] for align in aligns_final]

    alignments_on_genome = "_".join([
        ":".join([align['chr'], str(align['start']), str(align['end']), align['strand']])
        for align in aligns_final
    ])

    alignments_on_read = "_".join([
        ":".join([align['chr'], str(align['start_position_M']), str(align['end_position_M']), align['strand']])
        for align in aligns_final
    ])

    summary_rows2.append({
        'read_name': read_name,
        'num_alignments': num_alignments_R2,
        'original_num_alignments': num_original_alignments_R2,
        'chr_list': chr_list_R2,
        'original_chr_list': original_chr_list_R2,
        'starting_position': positions,
        'ending_position': end_positions,
        'strand': strands,
        'cigar': cigars,
        'alignments_on_genome': alignments_on_genome,
        'alignments_on_read': alignments_on_read
    })


df_summary2 = pd.DataFrame(summary_rows2)
df_summary2['sample_id'] = sample_id


bed_file_R1 = os.path.join(bed_dir, f"{sample_id}_R1.bed")
with open(bed_file_R1, "w") as f:
    for read_name, aligns in reads1_dict_final.items():
        for aln in aligns:
            f.write(f"{aln['chr']}\t{aln['start']}\t{aln['end']}\t{read_name}\t100\t{aln['strand']}\n")


bed_file_R2 = os.path.join(bed_dir, f"{sample_id}_R2.bed")
with open(bed_file_R2, "w") as f:
    for read_name, aligns in reads2_dict_final.items():
        for aln in aligns:
            f.write(f"{aln['chr']}\t{aln['start']}\t{aln['end']}\t{read_name}\t100\t{aln['strand']}\n")



if df_summary1.empty:
    with open(f"{bed_dir}/{sample_id}_stats.txt", "a") as log:
        log.write(f"[WARN] R1: no alignments passed filtering → skipping TSV for {sample_id}\n")
else:
    df_summary1['alignments_on_genome_list'] = df_summary1['alignments_on_genome'].str.split('_')
    df_summary1['alignments_on_read_list'] = df_summary1['alignments_on_read'].str.split('_')
    columns_to_explode = ['chr_list','starting_position','ending_position','strand','cigar',
                          'alignments_on_genome_list','alignments_on_read_list']
    master_df1_final = df_summary1.explode(columns_to_explode).reset_index(drop=True)
    master_df1_final.to_csv(os.path.join(bed_dir, f"{sample_id}_R1_df.tsv"), sep="\t", index=False)

if df_summary2.empty:
    with open(f"{bed_dir}/{sample_id}_stats.txt", "a") as log:
        log.write(f"[WARN] R1: no alignments passed filtering → skipping TSV for {sample_id}\n")
else:
    df_summary2['alignments_on_genome_list'] = df_summary2['alignments_on_genome'].str.split('_')
    df_summary2['alignments_on_read_list'] = df_summary2['alignments_on_read'].str.split('_')
    columns_to_explode = ['chr_list','starting_position','ending_position','strand','cigar',
                          'alignments_on_genome_list','alignments_on_read_list']
    master_df2_final = df_summary2.explode(columns_to_explode).reset_index(drop=True)
    master_df2_final.to_csv(os.path.join(bed_dir, f"{sample_id}_R2_df.tsv"), sep="\t", index=False)

