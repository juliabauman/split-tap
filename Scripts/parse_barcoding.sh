#!/bin/bash
# split-pipe barcode parsing (pre mode only).
# Usage: parse_barcoding.sh <R1.fastq.gz> <R2.fastq.gz> <output_dir> <genome_dir>

R1=$1
R2=$2
OUTPUT_DIR=$3
GENOME_DIR=$4   # config genome_dir (split-pipe requires one even in --mode pre)

# genome_dir is a placeholder: alignment is done on all files together later
split-pipe \
    --mode pre \
    --chemistry v1 \
    --genome_dir "$GENOME_DIR" \
    --fq1 $R1 \
    --fq2 $R2 \
    --output_dir $OUTPUT_DIR
