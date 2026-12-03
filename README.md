# SPLiT-TAP-seq Analysis Pipeline

A Snakemake pipeline for processing SPLiT-TAP-seq data with support for both single and paired guide modes.

## Overview

This pipeline processes SPLiT-TAP-seq data from raw FASTQ files through to cDNA and gRNA UMI counts per cell, supporting:
- **Single guide mode**: CROP-seq-opti guide expression vector
- **Paired guide mode**: CROP-seq-multi guide expression vector with tRNAs Pro, Ala, Gln

The pipeline handles both cDNA (gene expression) and CROP (for gRNA (pair) assignment) data in parallel.

## Directory Structure

```
.
├── Snakefile              # Main pipeline file
├── config.yaml            # Configuration file
├── environment.yml        # Conda environment specification
├── rules/                 # Snakemake rule files
│   ├── cdna_processing.smk
│   ├── crop_processing.smk
│   ├── star_alignment.smk
│   └── final_outputs.smk
├── Scripts/               # Analysis scripts (symlinked from previous analyses)
├── i7_barcodes.csv        # Sample barcoding information
├── all_spacer_pairs_rc.csv      # Guide pair library (paired mode)
└── targetingGuides_Final.csv    # Guide library (single mode)
```

## Setup

### 1. Environment Setup

This pipeline requires a conda environment with all necessary dependencies. Create the environment from the included specification:

```bash
# Create the environment
conda env create -f environment.yml

# Activate the environment
conda activate split-tap
```

The environment includes:
- **split-pipe** (v1.1.1) - SPLiT-seq barcode parsing (Note: The Parse Biosciences software version used in this pipeline can be obtained free of charge through Parse's support email. Simply reach out to support@parsebiosciences.com and mention you'd like a copy of split-pipe v1.1.1" to use with split-tap.)
- **cutadapt** (v4.6) - Adapter trimming
- **STAR** - RNA-seq alignment (via subread package)
- **samtools** - BAM file manipulation
- **featureCounts** (subread v2.0.8) - Gene counting
- **umi_tools** (v1.1.6) - UMI deduplication
- **pigz** (v2.8) - Parallel gzip
- **Python 3.10** with pandas, pysam, biopython
- **scanpy** and analysis packages

**Note:** You must activate this environment before running the pipeline.

### 2. Input Data Structure

Organize your FASTQ files in the following structure:
```
data_dir/
  ├── WELL_1/    # cDNA files (e.g., A1_1/)
  │   ├── *_R1.fastq.gz
  │   └── *_R2.fastq.gz
  └── WELL_2/    # CROP files (e.g., A1_2/)
      ├── *_R1.fastq.gz
      └── *_R2.fastq.gz
```

Where `WELL` matches entries in your `config.yaml` (e.g., A1, A2, etc.)

### 3. Configuration Files

#### config.yaml
Edit the main configuration file to specify:
- `guide_mode`: "single" or "paired"
- `data_dir`: Path to raw FASTQ files
- `wells`: List of wells to process (e.g., ["A1", "A3", "A4"])
- `genome_dir`: split-pipe reference genome (used for barcode parsing)
- `star_genome_dir`: Path to STAR index
- `star_gtf`: Path to GTF file
- Thread and memory settings

#### i7_barcodes.csv
Format:
```csv
well,sample_name,i7_index
A1,PCR_P7_1,AAGTAGAG
A2,PCR_P7_2,TGTTCCGA
```

#### Guide Library Files

**For paired mode** - `all_spacer_pairs_rc.csv`:
Spacer 2 is in the R2 read, so give its reverse complement seq
```csv
Guide1-Guide2_Name,Seq1,Seq2,Seq2_rc,Seq1-Seq2_rc
enh1_guide1-enh2_guide1,GGGCAACTGCTTATCTAACAT,GCCAAACCACAGGCTCCCTCA,TGAGGGAGCCTGTGGTTTGGC,GGGCAACTGCTTATCTAACATTGAGGGAGCCTGTGGTTTGGC
```

**For single mode** - `targetingGuides_Final.csv`:
```csv
type,chromosome,start,end,guide_name,score,strand,guide_seq,guide_seq_wG,PAM,position
promoter_targeting,chr7,107044723,107044742,GENE1_guide1,0,+,ACACGGAGCAGACGCGCGCC,GACACGGAGCAGACGCGCGCC,NNN,chr7:107044723-107044742
```

## Running the Pipeline

Activate the conda environment first:
```bash
conda activate split-tap
```

### Dry Run (Test)
```bash
snakemake -n
```

### Local Execution
```bash
snakemake --cores 8
```


## Pipeline Workflow

### Common Steps (Both Modes)
1. **cDNA/Gene counts Processing**:
   - Parse cell barcoding (split-pipe)
   - Cutadapt adapter/polyA trimming
   - Add i7 index to cell barcodes
   - STAR alignment
   - Add cell barcode/UMI tags
   - featureCounts
   - UMI dedup & counting with umi_tools

### Paired Guide Mode
2. **CROP Processing**:
   - Extract spacer from R2 to R1 header
   - Parse cell barcoding
   - Add i7 index
   - Extract first spacer to header
   - Extract second spacer to header
   - Combine all wells
   - Extract guide information
   - Guide pair assignment (`assign_guide_pairs.py`):
     - Correct each spacer to the library (unique match within 1 substitution or 1-base indel)
     - Assign pair names
     - Collapse UMIs within cell + pair (Hamming distance 1)
     - Chimera correction (theseus, read-based TPT)
     - Count UMIs per cell + pair
   - Assign tRNA per cell

### Single Guide Mode
2. **CROP Processing**:
   - Parse barcoding
   - Add i7 index
   - Combine all wells
   - Extract spacers and assign them to the library (exact or unique match within 1 substitution/1-base indel)
   - Collapse UMIs within cell + guide
   - Chimera correction (theseus, read-based TPT)
   - Count guides

## Output Files

### Final Outputs (Data/)
- `combined_cDNA_counts.tsv` - Combined gene expression counts across all wells
- `guide_cDNA_counts.tsv` - gRNA + gene counts in one long table
- `plots/cell_knee_plot.pdf`, `cell_umi_summary.tsv` - Knee plot and per-cell UMI totals
- **Paired mode**:
  - `guide_counts.txt` - gRNA pair counts per cell
  - `tRNA_assignments.txt` - Dominant tRNA per cell
- **Single mode**:
  - `guide_counts.txt` - Single gRNA counts per cell

### Intermediate Files
All CROP intermediates are temporary. Kept cDNA intermediates:
- `barcoded_fastqs/` - Barcoded cDNA FASTQ files per well
- `star_outputs/` - STAR alignment results per well
- `featureCounts/` - featureCounts outputs per well
- `final_outputs/` - Per-well cDNA counts

## Key Features

1. **Flexible Input**: Supports variable numbers of wells and samples
2. **Efficient Processing**: Parallelizes across wells
3. **Resource Management**: Configurable threads and memory per rule
4. **Mode Switching**: Single configuration file controls single vs paired guide workflows
5. **Adapter Trimming**: Always applies cutadapt to cDNA reads for quality
6. **Guide Error Correction**: Spacers are corrected to the guide library and UMIs collapsed before
   theseus chimera filtering, and corrected sequences carry through to the final counts

## Troubleshooting

### Missing Input Files
Ensure your data directory structure matches the expected format (WELL_1 and WELL_2 folders)

### Memory Issues
Increase memory in `config.yaml`:
- `resources.parse_mem`: For split-pipe
- `resources.star_mem`: For STAR alignment
- `resources.featurecounts_mem`: For featureCounts

### Thread Allocation
Adjust thread counts in `config.yaml` based on available resources
