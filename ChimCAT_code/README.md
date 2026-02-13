# ChimCAT
_Chimeric Characterization and Analysis of Transcripts_

3-step bioinformatics pipeline for identification and characterization of chimeric transcripts. 
The steps must be run in the following order:

----------------------------------------
STEP 1 — Filter BAM and extract alignments
----------------------------------------

Run:

python3 part1.py \
    -i <input.bam> \
    -o <output_directory> \
    [-c <chr_oligo>] \
    [-cv <chr_on_vector>] \
    [-sm <starting_matches>]

Required:
- -i  : sorted BAM file
- -o  : output directory

Optional:
- -c  : chromosome where oligo is expected to bind
- -cv : chromosome that can be contained in the vector
- -sm : minimum number of starting matches for R1 (default: 20)

Output:
- *_R1.bed
- *_R2.bed
- *_R1_df.tsv
- *_R2_df.tsv
- *_stats.txt

These files are required for STEP 2 and STEP 3.


----------------------------------------
STEP 2 — Annotate BED files
----------------------------------------

Sort and annotate BED files using bedtools:

bedtools sort -i <R1.bed> > <R1.sorted.bed>
bedtools closest -a <R1.sorted.bed> -b <annotation.gtf> -d -D ref -t all > <R1_after_annotation.bed>

Repeat the same for R2.

Input:
- BED files from STEP 1
- Annotation GTF (genome + vector)

Output:
- *_R1_after_annotation.bed
- *_R2_after_annotation.bed

----------------------------------------
Reference Genome and Annotation
----------------------------------------

Reference genome:

The reference genome used for alignment is the mm9 mouse genome concatenated 
with the vector sequence, which was added as an additional chromosome named:

chrV

Annotation:

The genome annotation was generated starting from Ensembl 
(downloaded via UCSC Table Browser):

Track: Ensembl Genes  
Group: Genes and Gene Predictions  

The original GTF was processed in Python with the following steps:

1. Only exon features were retained (all other features removed).
2. For each gene, exons from all alternative transcripts were merged.
3. Exons were re-numbered per gene in increasing genomic order.

This means:
- Each gene has a single exon 1, exon 2, exon 3, etc.
- The total number of exons per gene may be greater than in any single transcript.
- All alternative transcript exons are represented.

Finally, the manually curated annotation of the vector (chrV) was appended to 
the modified genome annotation.

----------------------------------------
STEP 3 — Merge annotations and classify reads
----------------------------------------

Run:

python3 part2.py \
    -i1 <R1_after_annotation.bed> \
    -i2 <R2_after_annotation.bed> \
    -t1 <R1_df.tsv> \
    -t2 <R2_df.tsv> \
    -o <final_output_directory> \
    [-c <chr_oligo>] \
    [--oligo-orientation <sense|antisense>] \
    --genome_fasta <reference.fa>

Required:
- annotated BED files (from STEP 2)
- TSV files (from STEP 1)
- reference FASTA (indexed)

Output:
- non-chimeric reads
- chimeric reads
- optionally structurally valid/invalid chimeric reads


----------------------------------------
Dependencies
----------------------------------------

- Python 3
- pysam
- pandas
- numpy
- bedtools

Run the steps sequentially for each sample.
