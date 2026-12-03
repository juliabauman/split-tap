# Rules for CROP/guide processing
# Different workflows for single vs paired guide modes

# Helper to get CROP FASTQ files from folder
def get_crop_fastqs(wildcards):
    """Get R1 and R2 FASTQ files from CROP folder"""
    folder = WELL_FOLDERS["crop"][wildcards.well]
    fastqs = sorted(glob.glob(os.path.join(folder, "*.fastq.gz")) +
                    glob.glob(os.path.join(folder, "*.fq.gz")))
    if len(fastqs) < 2:
        raise ValueError(f"Expected at least 2 FASTQ files in {folder}, found {len(fastqs)}")
    return {"r1": fastqs[0], "r2": fastqs[1]}


# PAIRED MODE RULES
if GUIDE_MODE == "paired":

    rule crop_spacer_to_r1header: #split-pipe removes R2 file, so need to get guide data from there before extracting cell barcodes.
        """Extract spacer from R2 and add to R1 header"""
        input:
            unpack(get_crop_fastqs)
        output:
            r1 = temp(f"{OUTPUT_DIR}/fastq_files/{{well}}/CROP_R1_spacerAdded.fq.gz"),
            r2 = temp(f"{OUTPUT_DIR}/fastq_files/{{well}}/CROP_R2_spacerAdded.fq.gz")
        shell:
            """
            ml python/3.6
            python3 {SCRIPTS_DIR}/spacer_to_R1header.py {input.r1} {input.r2} {output.r1} {output.r2}
            """

    rule crop_boost_fastqs_paired:
        """Ensure spacer-added CROP fastqs have >= min reads (split-pipe requires 1M)"""
        input:
            r1 = f"{OUTPUT_DIR}/fastq_files/{{well}}/CROP_R1_spacerAdded.fq.gz",
            r2 = f"{OUTPUT_DIR}/fastq_files/{{well}}/CROP_R2_spacerAdded.fq.gz"
        output:
            r1 = temp(f"{OUTPUT_DIR}/boosted_fastqs/{{well}}/CROP_R1_boosted.fq.gz"),
            r2 = temp(f"{OUTPUT_DIR}/boosted_fastqs/{{well}}/CROP_R2_boosted.fq.gz")
        params:
            min_reads = MIN_CROP_READS,
            warn_reads = WARN_CROP_READS
        threads: 1
        shell:
            r"""
            set -euo pipefail
            mkdir -p $(dirname {output.r1})
            bash {SCRIPTS_DIR}/boost_fastqs_to_min_reads.sh {input.r1} {input.r2} {output.r1} {output.r2} {params.min_reads} {params.warn_reads}
            """

    rule crop_parse_barcoding_paired:
        """Parse barcoding on spacer-modified CROP files"""
        input:
            r1 = f"{OUTPUT_DIR}/boosted_fastqs/{{well}}/CROP_R1_boosted.fq.gz",
            r2 = f"{OUTPUT_DIR}/boosted_fastqs/{{well}}/CROP_R2_boosted.fq.gz"
        output:
            temp(f"{OUTPUT_DIR}/barcoded_fastqs/{{well}}/CROP_barcode_head.fastq.gz")
        params:
            genome_dir = GENOME_DIR,
            output_dir = OUTPUT_DIR
        resources:
            mem_mb = lambda wildcards, attempt: int(config["resources"]["parse_mem"].replace("G", "000")) * attempt
        threads: config["threads"]["parse"]
        shell:
            """
            ml biology
            ml star
            bash {SCRIPTS_DIR}/parse_barcoding.sh {input.r1} {input.r2} {params.output_dir}/barcoded_fastqs {params.genome_dir}
            mv {params.output_dir}/barcoded_fastqs/process/barcode_head.fastq.gz {output}
            """

    rule crop_add_index_paired:
        """Add i7 index to CROP cell barcodes"""
        input:
            f"{OUTPUT_DIR}/barcoded_fastqs/{{well}}/CROP_barcode_head.fastq.gz"
        output:
            temp(f"{OUTPUT_DIR}/barcoded_fastqs/{{well}}/CROP_barcode_head_wIndex.fastq.gz")
        params:
            i7_index = get_i7_index
        threads: config["threads"]["pigz"]
        shell:
            """
            bash {SCRIPTS_DIR}/combine_cell_bcs.sh {input} {output} {params.i7_index}
            """

    rule crop_spacer_to_header:
        """Extract first spacer from read sequence to header"""
        input:
            f"{OUTPUT_DIR}/barcoded_fastqs/{{well}}/CROP_barcode_head_wIndex.fastq.gz"
        output:
            temp(f"{OUTPUT_DIR}/barcoded_fastqs/{{well}}/CROP_barcode_head_spacer1.fastq.gz")
        shell:
            """
            bash {SCRIPTS_DIR}/spacer_to_header.sh {input} {output}
            """

    rule crop_extract_spacer2:
        """Extract second spacer from read sequence to header"""
        input:
            f"{OUTPUT_DIR}/barcoded_fastqs/{{well}}/CROP_barcode_head_spacer1.fastq.gz"
        output:
            temp(f"{OUTPUT_DIR}/barcoded_fastqs/{{well}}/CROP_barcode_head_wSpacers.fastq.gz")
        shell:
            """
            ml python/3.6
            python3 {SCRIPTS_DIR}/extract_spacer2.py {input} {output}
            """

    rule crop_combine_wells_paired:
        """Combine all CROP files from all wells"""
        input:
            expand(f"{OUTPUT_DIR}/barcoded_fastqs/{{well}}/CROP_barcode_head_wSpacers.fastq.gz",
                   well=CROP_WELLS)
        output:
            temp(f"{OUTPUT_DIR}/barcoded_fastqs/all_CROP_barcoded.fastq.gz")
        threads: config["threads"]["pigz"]
        shell:
            """
            zcat {input} | pigz -p {threads} > {output}
            """

    rule crop_extract_guides_paired:
        """Extract cell barcode, UMI, spacers and tRNA per read; collapse to read counts"""
        input:
            f"{OUTPUT_DIR}/barcoded_fastqs/all_CROP_barcoded.fastq.gz"
        output:
            summary = temp(f"{OUTPUT_DIR}/CROP_summary.txt"),
            stats = temp(f"{OUTPUT_DIR}/CROP_summary_stats.txt"),
            read_counts = temp(f"{OUTPUT_DIR}/CROP_read_counts.txt")
        shell:
            """
            ml python/3.6
            python3 {SCRIPTS_DIR}/extract_guides.py {input} {output.summary} {output.stats} {output.read_counts}
            """

    rule crop_assign_guide_pairs:
        """Library-correct spacers, assign pairs, collapse UMIs, theseus filter, count"""
        input:
            read_counts = f"{OUTPUT_DIR}/CROP_read_counts.txt",
            spacer_pairs = config["spacer_pairs_csv"]
        output:
            ids = temp(f"{OUTPUT_DIR}/CROP_ids_dedup.txt"),
            counts = f"{OUTPUT_DIR}/guide_counts.txt",
            hist = f"{OUTPUT_DIR}/tpt_histogram.tsv"
        params:
            threshold = config["chimera_threshold"]
        resources:
            mem_mb=95000
        shell:
            """
            python3 {SCRIPTS_DIR}/assign_guide_pairs.py {input.read_counts} {input.spacer_pairs} \
                {output.ids} {output.counts} {output.hist} {params.threshold}
            """

    rule crop_trna_assign:
        """Assign tRNA for top guide in each cell"""
        input:
            f"{OUTPUT_DIR}/CROP_ids_dedup.txt"
        output:
            f"{OUTPUT_DIR}/tRNA_assignments.txt"
        shell:
            """
            python3 {SCRIPTS_DIR}/trna_assign.py {input} {output}
            """

# SINGLE MODE RULES
else:  # GUIDE_MODE == "single"

   #Ensure all CROP fastqs have at least 1M reads (required for splitpipe barcoding)
    rule crop_boost_fastqs:
       input:
          unpack(get_crop_fastqs)
       output:
          r1 = temp(f"{OUTPUT_DIR}/boosted_fastqs/{{well}}/R1.fastq.gz"),
          r2 = temp(f"{OUTPUT_DIR}/boosted_fastqs/{{well}}/R2.fastq.gz"),
       params:
          min_reads = MIN_CROP_READS,
          warn_reads = WARN_CROP_READS
       threads: 1
       shell:
          r"""
          set -euo pipefail
          mkdir -p $(dirname {output.r1})

          bash {SCRIPTS_DIR}/boost_fastqs_to_min_reads.sh {input.r1} {input.r2} {output.r1} {output.r2} {params.min_reads} {params.warn_reads}
        """

    rule crop_parse_barcoding_single:
        """Parse barcoding on CROP files"""
        input:
            r1 = f"{OUTPUT_DIR}/boosted_fastqs/{{well}}/R1.fastq.gz",
            r2 = f"{OUTPUT_DIR}/boosted_fastqs/{{well}}/R2.fastq.gz"
        output:
            temp(f"{OUTPUT_DIR}/barcoded_fastqs/{{well}}/CROP_barcode_head.fastq.gz")
        params:
            genome_dir = GENOME_DIR,
            output_dir = OUTPUT_DIR
        resources:
            mem_mb = lambda wildcards, attempt: int(config["resources"]["parse_mem"].replace("G", "000")) * attempt
        threads: config["threads"]["parse"]
        shell:
            """
            ml biology
            ml star
            bash {SCRIPTS_DIR}/parse_barcoding.sh {input.r1} {input.r2} {params.output_dir}/barcoded_fastqs {params.genome_dir}
            mv {params.output_dir}/barcoded_fastqs/process/barcode_head.fastq.gz {output}
            """

    rule crop_add_index_single:
        """Add i7 index to CROP cell barcodes"""
        input:
            f"{OUTPUT_DIR}/barcoded_fastqs/{{well}}/CROP_barcode_head.fastq.gz"
        output:
            temp(f"{OUTPUT_DIR}/barcoded_fastqs/{{well}}/CROP_barcode_head_wIndex.fastq.gz")
        params:
            i7_index = get_i7_index
        threads: config["threads"]["pigz"]
        shell:
            """
            bash {SCRIPTS_DIR}/combine_cell_bcs.sh {input} {output} {params.i7_index}
            """

    rule crop_combine_wells_single:
        """Combine all CROP files from all wells"""
        input:
            expand(f"{OUTPUT_DIR}/barcoded_fastqs/{{well}}/CROP_barcode_head_wIndex.fastq.gz",
                   well=CROP_WELLS)
        output:
            temp(f"{OUTPUT_DIR}/barcoded_fastqs/all_CROP_barcoded.fastq.gz")
        threads: config["threads"]["pigz"]
        shell:
            """
            zcat {input} | pigz -p {threads} > {output}
            """

    rule crop_process_guides_single:
        """Extract spacers, assign to library (exact or within 1 edit), drop unassigned reads"""
        input:
            fastq = f"{OUTPUT_DIR}/barcoded_fastqs/all_CROP_barcoded.fastq.gz",
            guide_lib = config["guide_library_csv"]
        output:
            guides = temp(f"{OUTPUT_DIR}/guides.txt")
        shell:
            """
            ml biology
            ml py-biopython
            python3 {SCRIPTS_DIR}/process_guides_new.py {input.fastq} {output.guides} {input.guide_lib}
            """

    rule crop_collapse_umis_single:
        """Collapse UMIs within (cell, guide)"""
        input:
            f"{OUTPUT_DIR}/guides.txt"
        output:
            temp(f"{OUTPUT_DIR}/guides_collapsed.txt")
        resources:
            mem_mb=95000
        shell:
            """
            python3 {SCRIPTS_DIR}/collapse_umis_single.py {input} {output}
            """

    rule crop_theseus_single:
        """Chimera correction using theseus (read #-based TPT)"""
        input:
            f"{OUTPUT_DIR}/guides_collapsed.txt"
        output:
            filtered = temp(f"{OUTPUT_DIR}/guides_filtered.txt"),
            hist = f"{OUTPUT_DIR}/tpt_histogram.tsv"
        params:
            threshold = config["chimera_threshold"]
        resources:
            mem_mb=95000
        shell:
            """
            python3 {SCRIPTS_DIR}/theseus_impl.py {input} {output.filtered} {params.threshold} {output.hist}
            """

    rule crop_count_guides_single:
        """Count guide UMIs per cell after filtering"""
        input:
            f"{OUTPUT_DIR}/guides_filtered.txt"
        output:
            f"{OUTPUT_DIR}/guide_counts.txt"
        shell:
            """
            python3 {SCRIPTS_DIR}/count_guides.py {input} {output}
            """
