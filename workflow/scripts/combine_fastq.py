#!/usr/bin/env python3
import gzip
import shutil
import sys

import pysam

# pylint: disable=undefined-variable

# logging to the snakemake log file
sys.stderr = open(snakemake.log[0], "w", encoding="utf-8")

COMPLEMENT_MAP = str.maketrans("ACGTN", "TGCAN")


def reverse_complement(seq):
    return seq.translate(COMPLEMENT_MAP)[::-1]


def combine_fastq(r1_file, r2_file, r3_file, bc_file, cdna_file, sequencer):
    # validate sequencer
    if sequencer not in ["miseq", "nextseq"]:
        print(
            f"ERROR: 'sequencer' must be 'miseq' or 'nextseq'. Found: {sequencer}",
            file=sys.stderr,
        )
        sys.exit(1)

    n_reads = 0
    with pysam.FastxFile(r1_file) as f1, pysam.FastxFile(r2_file) as f2, gzip.open(
        bc_file, "wt"
    ) as out:
        it1, it2 = iter(f1), iter(f2)
        while True:
            r1 = next(it1, None)
            r2 = next(it2, None)
            if r1 is None and r2 is None:
                break
            # R1 and R2 must be read in lockstep: a length or name mismatch
            # would silently pair barcodes with the wrong reads
            if r1 is None or r2 is None:
                raise ValueError(
                    f"R1 and R2 have different numbers of reads "
                    f"(diverged after {n_reads} reads): {r1_file}, {r2_file}"
                )
            if r1.name != r2.name:
                raise ValueError(
                    f"read name mismatch at read {n_reads + 1}: "
                    f"R1={r1.name} R2={r2.name}"
                )
            n_reads += 1

            # process R2 based on the sequencer
            r2_seq = r2.sequence
            r2_qual = r2.quality if r2.quality is not None else ""

            if sequencer == "nextseq":
                r2_seq = reverse_complement(r2_seq)
                r2_qual = r2_qual[::-1]

            r1_seq = r1.sequence
            r1_qual = r1.quality if r1.quality is not None else ""

            # concatenate R2 and R1
            combined_seq = r2_seq + r1_seq
            combined_qual = r2_qual + r1_qual

            # build the header using R2 information
            header = "@" + r2.name
            if r2.comment:
                header += " " + r2.comment

            # write output
            out.write(f"{header}\n{combined_seq}\n+\n{combined_qual}\n")

    print(f"combined {n_reads} read pairs", file=sys.stderr)

    # copy r3_file to cdna_file
    with open(r3_file, "rb") as f_in, open(cdna_file, "wb") as f_out:
        shutil.copyfileobj(f_in, f_out)


if __name__ == "__main__":
    combine_fastq(
        r1_file=snakemake.input.r1,
        r2_file=snakemake.input.r2,
        r3_file=snakemake.input.r3,
        bc_file=snakemake.output.bc,
        cdna_file=snakemake.output.cdna,
        sequencer=snakemake.params.sequencer,
    )
