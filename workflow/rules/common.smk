import os
import re
import glob
import pandas as pd
from snakemake.utils import validate


# reference a single feature subdir if multiple
PRIMARY_STAR_FEATURE = (
    str(config.get("star", {}).get("features", "GeneFull")).split() or ["GeneFull"]
)[0]

# optional mature-miRNA-first STARsolo pass: reads assigned to a mature miRNA
# are counted there and removed before the genome STARsolo pass
MIRNA_FIRST = str(config.get("star", {}).get("mirna_first", False)).lower() == "true"
if MIRNA_FIRST and not str(config.get("star", {}).get("mirna_index", "")).strip():
    raise ValueError("star.mirna_first is enabled but star.mirna_index is not set.")


def get_genome_starsolo_read(wildcards, read):
    """
    input reads for the genome STARsolo pass: trimmed reads, or the reads left
    after removing mature-miRNA-assigned reads when star.mirna_first is enabled
    """
    if MIRNA_FIRST:
        return os.path.join(
            config["out_dir"],
            f"mapped_mirna/{wildcards.sample}_{read}_filtered.fastq.gz",
        )
    return os.path.join(
        config["out_dir"], f"trimmed/{wildcards.sample}_{read}_trimmed.fastq.gz"
    )


def get_sample_ids(wildcards):
    ckpt = checkpoints.parse_demux.get()
    sample_file = ckpt.output.sample_ids
    with open(sample_file) as f:
        samples = f.read().strip().splitlines()

    return samples


def get_fastqs_for_sample(wildcards):
    """
    detects the demultiplexed FASTQ files for a given sample and returns a dictionary
    only used by merge_fastq in bcl mode
    """
    pattern = os.path.join(
        config["out_dir"], "demuxed", "**", f"{wildcards.sample}_S*_R*_001.fastq.gz"
    )
    matches = sorted(glob.glob(pattern, recursive=True))

    if len(matches) < 3:
        raise FileNotFoundError(
            f"Did not find at least 3 FASTQ files for sample={wildcards.sample} matching {pattern}"
        )

    R1 = next((f for f in matches if "_R1_" in f), None)
    R2 = next((f for f in matches if "_R2_" in f), None)
    R3 = next((f for f in matches if "_R3_" in f), None)
    if not (R1 and R2 and R3):
        raise FileNotFoundError(
            f"Could not identify R1, R2, R3 among these matches: {matches}"
        )

    return {"r1": R1, "r2": R2, "r3": R3}


def get_mirtop_counts(wildcards):
    """
    finds the reorganized BAM files and expects a matching mirtop.tsv
    """
    checkpoint_output = checkpoints.split_bam_by_barcode.get(
        **wildcards
    ).output.split_dir
    bam_files = glob.glob(os.path.join(checkpoint_output, "*.bam"))
    bam_files = [f for f in bam_files if "invalid_barcodes" not in f]

    return [f.replace(".bam", "_mirtop.tsv") for f in bam_files]
