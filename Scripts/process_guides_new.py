"""Single mode: extract spacers from CROP reads and assign them to the guide library.

Each read's spacer (between start_seq and end_seq) is matched to the library exactly,
or snapped to a unique library spacer within 1 substitution or 1-base insertion/deletion
(see spacer_correction.py). Reads with no spacer or no unique match are dropped.

Output (guides.txt): one row per assigned read: spacer (library sequence) cell umi gRNA_name

Usage: process_guides_new.py <in.fastq.gz> <out guides.txt> <guide_library.csv>
"""
import csv
import gzip
import sys

from Bio import SeqIO

from spacer_correction import SpacerCorrector

#note: Use python3.9 versions of the modules

input_fastq = sys.argv[1]
output_txt = sys.argv[2]
guide_library_csv = sys.argv[3]

print("Input FASTQ file: {0}".format(input_fastq))
print("Output TXT file: {0}".format(output_txt))
print("Guide library CSV: {0}".format(guide_library_csv))


# Load guide sequences from a CSV file into a dictionary
def load_guide_sequences(filename):
    guide_dict = {}
    with open(filename, mode='r') as infile:
        reader = csv.reader(infile)
        next(reader)  # Skip header
        for rows in reader:
            guide_dict[rows[8]] = rows[4]
    return guide_dict


guide_dict = load_guide_sequences(guide_library_csv)
corrector = SpacerCorrector(guide_dict.keys())

start_seq = "GAAAGGACGAAACACC"
end_seq = "GTTTAAGAGCTATGCT"

with open(output_txt, 'w', newline='') as csvfile:
    writer = csv.writer(csvfile, delimiter='\t', lineterminator='\n')
    writer.writerow(['spacer', 'cell', 'umi', 'gRNA_name'])

    with gzip.open(input_fastq, "rt") as fastq_file:
        for record in SeqIO.parse(fastq_file, "fastq"):
            cell_umi_parts = record.id.split("__")
            if len(cell_umi_parts) < 5:
                continue  # Skip reads that don't have the expected format
            cell = cell_umi_parts[3]
            umi = cell_umi_parts[4]

            read_seq = str(record.seq)
            start_pos = read_seq.find(start_seq)
            end_pos = read_seq.find(end_seq)
            if start_pos == -1 or end_pos == -1:
                continue

            spacer_start = start_pos + len(start_seq)
            if not (spacer_start < end_pos and end_pos - spacer_start < 24):
                continue  # no spacer

            lib_seq, _ = corrector.correct(read_seq[spacer_start:end_pos])
            if lib_seq is None:
                continue  # no unique library match within 1 edit

            writer.writerow([lib_seq, cell, umi, guide_dict[lib_seq]])
