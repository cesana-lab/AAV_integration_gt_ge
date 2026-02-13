import pandas as pd
import argparse
import os
import subprocess
import sys

parser = argparse.ArgumentParser(
    description="Process annotated BED and TSV alignment info for summary output"
)
parser.add_argument("-i1", "--input1", required=True, help="Annotated BED file for R1")
parser.add_argument("-i2", "--input2", required=True, help="Annotated BED file for R2")
parser.add_argument("-t1", "--input_tsv1", required=True, help="TSV for R1 (exploded alignments)")
parser.add_argument("-t2", "--input_tsv2", required=True, help="TSV for R2 (exploded alignments)")
parser.add_argument("-o", "--output_dir", required=True, help="Output directory for merged files")

parser.add_argument('-c', '--chr-oligo', required=False, default=None,
                    help='Chromosome where the oligo is expected to bind (optional)')
parser.add_argument('--oligo-orientation', required=False, default=None,
                    help="Orientation of oligo relative to gene: 'sense' or 'antisense' (optional)")
parser.add_argument('--genome_fasta', required=True, help="Path to the vector FASTA file")

args = parser.parse_args()

input_bed_r1 = args.input1
input_bed_r2 = args.input2
input_tsv_r1 = args.input_tsv1
input_tsv_r2 = args.input_tsv2
output_dir = args.output_dir
chr_oligo = args.chr_oligo
oligo_orientation = args.oligo_orientation
genome_fasta = args.genome_fasta

os.makedirs(output_dir, exist_ok=True)

if chr_oligo=="None":
    chr_oligo=None
if oligo_orientation=="None":
    oligo_orientation=None


if not os.path.exists(args.input_tsv1):
    print(f"[WARN] R1 TSV not found → skipping {args.input_tsv1}")
    sys.exit(0)

if not os.path.exists(args.input_tsv2):
    print(f"[WARN] R2 TSV not found → skipping {args.input_tsv2}")
    sys.exit(0)

bed_columns = [
    "chr_alignment", "start_alignment", "end_alignment", "read_name_alignment", "score_alignment", "strand_alignment",
    "seqname", "source", "feature", "start", "end", "score", "strand", "frame",
    "gene_id_transcript_id", "gene_name", "esoni_elisa", "esone_new", "distance"]

bed_r1 = pd.read_csv(args.input1, sep="\t", header=None, names=bed_columns)
bed_r2 = pd.read_csv(args.input2, sep="\t", header=None, names=bed_columns)

tsv_r1 = pd.read_csv(args.input_tsv1, sep="\t")
tsv_r2 = pd.read_csv(args.input_tsv2, sep="\t")

unique_ids = tsv_r1["sample_id"].unique()
if len(unique_ids) != 1:
    raise ValueError(f"Attesi 1 sample_id in {input_tsv_r1}, trovati {unique_ids}")


sample_id = unique_ids[0].replace("bam", "") if isinstance(unique_ids[0], str) else unique_ids[0]

stats_log_path = os.path.join(args.output_dir, f"stats_{sample_id}.txt")

bed_r1["sample_id"] = sample_id
bed_r2["sample_id"] = sample_id

def collapse_annotations(df_bed):
    alignment_key = ["chr_alignment", "start_alignment", "end_alignment", "read_name_alignment", "strand_alignment", "sample_id"]
    annotation_fields = ["gene_name", "start", "end", "esone_new", "distance"]

    grouped = df_bed.groupby(alignment_key)[annotation_fields].agg(list).reset_index()
    grouped['distance'] = grouped['distance'].apply(lambda x: list(set(x)))

    df_cleaned = df_bed.drop_duplicates(
        subset=alignment_key)
    final_df = df_cleaned.merge(grouped, on=alignment_key, how="left")
    final_df = final_df.drop(columns=[col for col in final_df.columns if col.endswith("_x")])
    final_df = final_df.rename(columns={col: col.replace("_y", "") for col in final_df.columns if col.endswith("_y")})
    return final_df

final_df_r1 = collapse_annotations(bed_r1)
final_df_r2 = collapse_annotations(bed_r2)

for df in [final_df_r1, final_df_r2]:
    df["new_genename"] = df["gene_name"].apply(lambda x: "@".join(sorted(set(x))) if isinstance(x, list) else "")
    all_names = df["new_genename"].unique()
    single_genes = [name for name in all_names if "@" not in name]
    single_set = set(single_genes)

    replacements = {}
    for name in all_names:
        if "@" in name:
            parts = [p.strip() for p in name.split("@")]
            if len(parts) == 2:
                gene1, gene2 = parts
                gene1_in_solo = gene1 in single_set
                gene2_in_solo = gene2 in single_set

                if gene1_in_solo and not gene2_in_solo:
                    replacements[name] = gene1
                elif gene2_in_solo and not gene1_in_solo:
                    replacements[name] = gene2

    def conditional_replace(row):
        current_name = row["new_genename"]
        if row["chr_alignment"] != "chrV" and current_name in replacements:
            return replacements[current_name]
        return current_name

    df["new_genename"] = df.apply(conditional_replace, axis=1)

    columns_to_drop = ['seqname', 'start', 'end', 'score', 'frame']
    df.drop(columns=columns_to_drop, inplace=True)


columns_to_drop_tsv = [
    'num_alignments', 'original_num_alignments', 'original_chr_list',
    'alignments_on_genome_list', 'alignments_on_read_list'
]

def clean_and_rename_tsv(df):
    df = df.drop(columns=columns_to_drop_tsv)
    df = df.rename(columns={
        "chr_list": "chr_alignment",
        "starting_position": "start_alignment",
        "ending_position": "end_alignment",
        "read_name": "read_name_alignment",
        "strand": "strand_alignment"
    })
    df["sample_id"] = df["sample_id"].apply(lambda x: x.replace("bam", "") if isinstance(x, str) else x)
    return df

tsv_r1 = clean_and_rename_tsv(tsv_r1)
tsv_r2 = clean_and_rename_tsv(tsv_r2)

merged_df_r1 = tsv_r1.merge(
    final_df_r1,
    on=["sample_id", "read_name_alignment", "start_alignment", "end_alignment", "chr_alignment", "strand_alignment"],
    how="left"
)

merged_df_r2 = tsv_r2.merge(
    final_df_r2,
    on=["sample_id", "read_name_alignment", "start_alignment", "end_alignment", "chr_alignment", "strand_alignment"],
    how="left"
)

def aggregate_read_level(df_merged):
    group_keys = ["sample_id", "read_name_alignment"]

    fields_to_keep = ["alignments_on_genome", "alignments_on_read"]

    fields_to_aggregate = [
        "chr_alignment", "start_alignment", "end_alignment", "strand_alignment", "cigar",
        "score_alignment", "source", "feature", "strand", "gene_id_transcript_id", "esoni_elisa",
        "gene_name", "esone_new", "distance", "new_genename"
    ]

    def flatten_list(series):
        result = []
        for element in series:
            if isinstance(element, list):
                result.extend(element)
            else:
                result.append(element)
        return result

    agg_dict = {col: flatten_list for col in fields_to_aggregate}
    agg_dict.update({col: 'first' for col in fields_to_keep})

    read_level_df = df_merged.groupby(group_keys).agg(agg_dict).reset_index()

    return read_level_df

read_level_r1 = aggregate_read_level(merged_df_r1)
read_level_r2 = aggregate_read_level(merged_df_r2)


def identify_chimeric_reads(read_level_df, chr_oligo=None, label="R", log_file=None):
    result = {}

    mask = read_level_df["chr_alignment"].apply(lambda chrs: len(set(chrs)) > 1)
    chimeric_df = read_level_df[mask].copy()
    non_chimeric_df = read_level_df[~mask].copy()

    if log_file:
        log_file.write(f"[{label}] Non-chimeric reads: {len(non_chimeric_df)} out of {len(read_level_df)}\n")
        log_file.write(f"[{label}] Chimeric reads: {len(chimeric_df)}\n")

    result["non_chimeric"] = non_chimeric_df

    if chimeric_df.empty:
        if log_file:
            log_file.write(f"[{label}] No chimeric reads to process further.\n")
        return result

    if chr_oligo is None:
        if log_file:
            log_file.write(f"[{label}] chr_oligo not provided → no structural split.\n")
        result["chimeric"] = chimeric_df
        return result

    good_structure = []
    bad_structure = []

    for _, row in chimeric_df.iterrows():
        chroms = row["chr_alignment"]
        if chr_oligo in chroms:
            if label == "R1":
                if isinstance(chroms, list) and chroms and chroms[0] == chr_oligo:
                    good_structure.append(row)
                else:
                    bad_structure.append(row)
            elif label == "R2":
                if isinstance(chroms, list) and chroms and chroms[0] != chr_oligo:
                    good_structure.append(row)
                else:
                    bad_structure.append(row)

    df_good = pd.DataFrame(good_structure)
    df_bad = pd.DataFrame(bad_structure)

    if log_file:
        log_file.write(f"[{label}] → Good chimeric structure (starts with {chr_oligo}): {len(df_good)}\n")
        log_file.write(f"[{label}] → Bad chimeric structure: {len(df_bad)}\n")

    result["chimeric_good"] = df_good
    result["chimeric_bad"] = df_bad

    return result

with open(stats_log_path, "w") as log_file:
    r1_results = identify_chimeric_reads(read_level_r1, chr_oligo=chr_oligo, label="R1", log_file=log_file)
    log_file.write("\n" + "=" * 40 + "\n\n")
    r2_results = identify_chimeric_reads(read_level_r2, chr_oligo=chr_oligo, label="R2", log_file=log_file)

import os
import numpy as np
from pathlib import Path
import tempfile

def extract_junction_nt(df, genome_fasta, debug_dir=None):
    if df is None or len(df) == 0:
        return df

    df = df.copy()
    if "overlapping_nt" not in df.columns:
        df["overlapping_nt"] = pd.Series(dtype="Int64")
    if "end_first_fragment" not in df.columns:
        df["end_first_fragment"] = None
    if "start_second_fragment" not in df.columns:
        df["start_second_fragment"] = None
    df["true_end_pos"] = None
    df["true_start_pos"] = None

    def as_list(x):
        return list(x) if isinstance(x, (list, tuple, np.ndarray)) else x

    def sanitize(start, end, min_len=2):
        s = int(start); e = int(end)
        if s < 0: s = 0
        if e <= s: e = s + min_len
        return s, e

    bed_rows = []
    assign_list = []

    uid = 0
    for idx, row in df.iterrows():
        chrs    = as_list(row.get('chr_alignment'))
        starts  = as_list(row.get('start_alignment'))
        ends    = as_list(row.get('end_alignment'))
        strands = as_list(row.get('strand_alignment'))

        if not (isinstance(chrs, list) and isinstance(starts, list) and isinstance(ends, list) and isinstance(strands, list)):
            continue
        if not (len(chrs) >= 2 and len(starts) >= 2 and len(ends) >= 2 and len(strands) >= 2):
            continue

        aor = row.get('alignments_on_read', None)
        if not isinstance(aor, str):
            continue
        parts = aor.split("_")

        L = min(len(chrs), len(starts), len(ends), len(strands))
        for i in range(L - 1):
            if chrs[i] == chrs[i+1]:
                continue
            try:
                gene_end     = int(parts[i].split(':')[2])
                vector_start = int(parts[i+1].split(':')[1])
            except Exception:
                break

            overlapping_nt = gene_end - vector_start
            df.at[idx, 'overlapping_nt'] = overlapping_nt
            overlap = abs(overlapping_nt)

            strand1, strand2 = str(strands[i]), str(strands[i+1])
            start1, end1     = int(starts[i]), int(ends[i])
            start2, end2     = int(starts[i+1]), int(ends[i+1])

            if strand1 == '+':
                first_anchor = end1
                gene_start   = end1 - overlap if overlap else end1
                gene_end_w   = end1 + 2
            else:
                first_anchor = start1
                gene_start   = start1 - 2
                gene_end_w   = start1 + overlap if overlap else start1

            if strand2 == '+':
                second_anchor = start2
                vec_start     = start2 - 2
                vec_end_w     = start2 + overlap if overlap else start2
            else:
                second_anchor = end2
                vec_start     = end2 - overlap if overlap else end2
                vec_end_w     = end2 + 2

            df.at[idx, "true_end_pos"]   = [first_anchor, strand1]
            df.at[idx, "true_start_pos"] = [second_anchor, strand2]

            s1, e1 = sanitize(gene_start, gene_end_w)
            s2, e2 = sanitize(vec_start,  vec_end_w)

            name_first  = f"{uid}|first";  uid += 1
            name_second = f"{uid}|second"; uid += 1

            bed_rows.append((str(chrs[i]),   s1, e1, name_first,  100, strand1))
            bed_rows.append((str(chrs[i+1]), s2, e2, name_second, 100, strand2))
            assign_list.append((idx, "first"))
            assign_list.append((idx, "second"))
            break

    if not bed_rows:
        df["overlapping_nt"] = df["overlapping_nt"].astype("Int64")
        df["end_first_fragment"]    = df["end_first_fragment"].fillna("")
        df["start_second_fragment"] = df["start_second_fragment"].fillna("")
        print("[DEBUG] Nessuna finestra accodata (0).")
        return df

    if debug_dir is not None:
        Path(debug_dir).mkdir(parents=True, exist_ok=True)
        bed_path = Path(debug_dir) / "junctions.bed"
        tsv_out  = Path(debug_dir) / "junctions.tsv"
        keep_files = True
    else:
        td = tempfile.TemporaryDirectory()
        bed_path = Path(td.name) / "junctions.bed"
        tsv_out  = Path(td.name) / "junctions.tsv"
        keep_files = False

    with open(bed_path, "w") as bedf:
        for chrom, s, e, name, score, strand in bed_rows:
            bedf.write(f"{chrom}\t{s}\t{e}\t{name}\t{score}\t{strand}\n")

    cmd = [
        "bedtools","getfasta",
        "-fi", str(genome_fasta),
        "-bed", str(bed_path),
        "-s",
        "-name",
        "-tab",
        "-fo", str(tsv_out),
    ]
    try:
        subprocess.run(cmd, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    except subprocess.CalledProcessError as e:
        if keep_files:
            print(f"[DEBUG] bedtools STDERR:\n{e.stderr}")
        raise RuntimeError(f"bedtools getfasta failed (rc={e.returncode}).")

    try:
        bed_size = os.path.getsize(bed_path)
        tsv_size = os.path.getsize(tsv_out) if tsv_out.exists() else 0
        print(f"[DEBUG] windows in BED: {len(bed_rows)} | BED size: {bed_size} bytes | TSV size: {tsv_size} bytes")
        with open(bed_path, "r") as bf:
            print("[DEBUG] BED head:\n" + "".join([next(bf) for _ in range(3)]))
        if tsv_size > 0:
            with open(tsv_out, "r") as tf:
                print("[DEBUG] TSV head:\n" + "".join([next(tf) for _ in range(3)]))
        else:
            print("[DEBUG] TSV vuoto: bedtools non ha prodotto righe.")
    except StopIteration:
        pass

    df["end_first_fragment"]    = df["end_first_fragment"].fillna("")
    df["start_second_fragment"] = df["start_second_fragment"].fillna("")
    lines = []
    if tsv_out.exists():
        with open(tsv_out, "r") as tf:
            lines = tf.read().splitlines()

    assigned = 0
    L = min(len(lines), len(assign_list))
    for j in range(L):
        ln = lines[j]
        parts = ln.split("\t", 1)
        seq = parts[1].strip() if len(parts) == 2 else ""
        idx, which = assign_list[j]
        if which == "first":
            df.at[idx, "end_first_fragment"] = seq
        else:
            df.at[idx, "start_second_fragment"] = seq
        if seq:
            assigned += 1

    print(f"[DEBUG] assegnati (non-vuoti): {assigned} su {len(assign_list)} (righe TSV: {len(lines)})")
    missing_first  = (df["end_first_fragment"].astype(str).str.len() == 0).sum()
    missing_second = (df["start_second_fragment"].astype(str).str.len() == 0).sum()
    print(f"[DEBUG] missing first: {missing_first} | missing second: {missing_second}")
    if keep_files:
        print(f"[DEBUG] Files salvati in: {bed_path}  e  {tsv_out}")

    df["overlapping_nt"] = df["overlapping_nt"].astype("Int64")
    if not keep_files:
        td.cleanup()
    return df


r1_non_chim = r1_results["non_chimeric"]
r2_non_chim = r2_results["non_chimeric"]

r1_non_chim.to_csv(os.path.join(output_dir, f"r1_non_chimeric_{sample_id}.tsv"),
                   sep="\t", index=False)
r2_non_chim.to_csv(os.path.join(output_dir, f"r2_non_chimeric_{sample_id}.tsv"),
                   sep="\t", index=False)

if "chimeric_good" in r1_results:
    r1_chim_good = r1_results["chimeric_good"]
    r1_chim_bad  = r1_results["chimeric_bad"]

    r1_chim_good = extract_junction_nt(
        r1_chim_good,
        genome_fasta,
        debug_dir=os.path.join(output_dir, "__bt_debug__", f"{sample_id}_R1")
    )

    r1_chim_bad.to_csv(os.path.join(output_dir, f"r1_chim_bad_{sample_id}.tsv"),
                       sep="\t", index=False)
    r1_chim_good.to_csv(os.path.join(output_dir, f"r1_chim_good_{sample_id}.tsv"),
                        sep="\t", index=False)

elif "chimeric" in r1_results:
    r1_chim = r1_results["chimeric"]
    r1_chim.to_csv(os.path.join(output_dir, f"r1_chimeric_{sample_id}.tsv"),
                   sep="\t", index=False)

if "chimeric_good" in r2_results:
    r2_chim_good = r2_results["chimeric_good"]
    r2_chim_bad  = r2_results["chimeric_bad"]

    r2_chim_good = extract_junction_nt(
        r2_chim_good,
        genome_fasta,
        debug_dir=os.path.join(output_dir, "__bt_debug__", f"{sample_id}_R2")
    )

    r2_chim_bad.to_csv(os.path.join(output_dir, f"r2_chim_bad_{sample_id}.tsv"),
                       sep="\t", index=False)
    r2_chim_good.to_csv(os.path.join(output_dir, f"r2_chim_good_{sample_id}.tsv"),
                        sep="\t", index=False)

elif "chimeric" in r2_results:
    r2_chim = r2_results["chimeric"]
    r2_chim.to_csv(os.path.join(output_dir, f"r2_chimeric_{sample_id}.tsv"),
                   sep="\t", index=False)



