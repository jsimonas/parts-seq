import os
from humanfriendly import parse_size


rule starsolo_mirna:
    """
    first STARsolo pass against a genome index built with a mature-miRNA-only
    GTF. Produces a per-cell mature miRNA count matrix; the gx tag marks reads
    assigned to a mature miRNA (unique- and multi-gene).
    """
    input:
        cdna_read=os.path.join(
            config["out_dir"], "trimmed/{sample}_cdna_trimmed.fastq.gz"
        ),
        bc_read=os.path.join(config["out_dir"], "trimmed/{sample}_bc_trimmed.fastq.gz"),
        bc_1="assets/barcodes/bc1_list.txt",
        bc_2="assets/barcodes/bc2_list.txt",
        index=config.get("star", {}).get("mirna_index", ""),
    output:
        bam=os.path.join(
            config["out_dir"],
            "mapped_mirna/{sample}_mirna_Aligned.sortedByCoord.out.bam",
        ),
        solo_dir=directory(
            os.path.join(config["out_dir"], "mapped_mirna/{sample}_mirna_Solo.out")
        ),
        star_logs=os.path.join(
            config["out_dir"], "mapped_mirna/{sample}_mirna_Log.final.out"
        ),
    params:
        out_prefix=lambda wc, output: output.bam.replace(
            "Aligned.sortedByCoord.out.bam", ""
        ),
        limit_ram=lambda wc: int(0.8 * parse_size(config["memory"])),
    threads: config.get("threads", 4)
    log:
        os.path.join(config["out_dir"], "logs/starsolo_mirna_{sample}.log"),
    conda:
        "../envs/star.yaml"
    shell:
        """
        set -euo pipefail

        STAR \
            --genomeDir {input.index} \
            --readFilesIn {input.cdna_read} {input.bc_read} \
            --soloCBwhitelist {input.bc_1} {input.bc_2} \
            --runThreadN {threads} \
            --outFileNamePrefix {params.out_prefix} \
            --readFilesCommand zcat \
            --runDirPerm All_RWX \
            --outSAMtype BAM SortedByCoordinate \
            --limitBAMsortRAM {params.limit_ram} \
            --outSAMattributes NH HI nM AS CR UR CB UB GX GN gx gn \
            --outSAMunmapped None \
            --alignIntronMax 1 \
            --outFilterMultimapScoreRange 0 \
            --outFilterMultimapNmax 10 \
            --outFilterScoreMinOverLread 0 \
            --outFilterMatchNminOverLread 0 \
            --outFilterMismatchNoverLmax 0.05 \
            --outFilterMatchNmin 15 \
            --soloType CB_UMI_Complex \
            --soloMultiMappers PropUnique EM \
            --soloFeatures Gene \
            --soloUMIdedup Exact \
            --soloCBposition 0_0_0_7 0_8_0_15 \
            --soloUMIposition 0_16_0_23 \
            --soloBarcodeReadLength 1 \
            --soloCBmatchWLtype EditDist_2 &> {log}
        """


rule filter_mirna_reads:
    """
    remove reads assigned to a mature miRNA in the first STARsolo pass from
    both trimmed FASTQs; the remaining reads go to the genome STARsolo pass.
    """
    input:
        bam=os.path.join(
            config["out_dir"],
            "mapped_mirna/{sample}_mirna_Aligned.sortedByCoord.out.bam",
        ),
        cdna_read=os.path.join(
            config["out_dir"], "trimmed/{sample}_cdna_trimmed.fastq.gz"
        ),
        bc_read=os.path.join(config["out_dir"], "trimmed/{sample}_bc_trimmed.fastq.gz"),
    output:
        names=os.path.join(
            config["out_dir"], "mapped_mirna/{sample}_mirna_assigned_reads.txt.gz"
        ),
        cdna_read=os.path.join(
            config["out_dir"], "mapped_mirna/{sample}_cdna_filtered.fastq.gz"
        ),
        bc_read=os.path.join(
            config["out_dir"], "mapped_mirna/{sample}_bc_filtered.fastq.gz"
        ),
    threads: config.get("threads", 4)
    log:
        os.path.join(config["out_dir"], "logs/filter_mirna_reads_{sample}.log"),
    conda:
        "../envs/filter_reads.yaml"
    shell:
        """
        set -euo pipefail
        exec 2> "{log}"

        names=$(mktemp)
        trap 'rm -f "$names"' EXIT

        # read names with a mature miRNA assignment (gx != "-") on any alignment
        samtools view -@ {threads} "{input.bam}" \
          | awk -F '\\t' '{{for (i = 12; i <= NF; i++) if ($i ~ /^gx:Z:/) {{ if ($i != "gx:Z:-") print $1; break }}}}' \
          | sort -u > "$names"

        echo "mature miRNA assigned reads: $(wc -l < "$names")" >&2
        gzip -c "$names" > "{output.names}"

        if [ -s "$names" ]; then
            seqkit grep -v -j {threads} -f "$names" "{input.cdna_read}" -o "{output.cdna_read}"
            seqkit grep -v -j {threads} -f "$names" "{input.bc_read}" -o "{output.bc_read}"
        else
            cp "{input.cdna_read}" "{output.cdna_read}"
            cp "{input.bc_read}" "{output.bc_read}"
        fi

        echo "cdna reads in/out: $(seqkit stats -T "{input.cdna_read}" | cut -f4 | tail -1) / $(seqkit stats -T "{output.cdna_read}" | cut -f4 | tail -1)" >&2
        """


rule starsolo:
    input:
        cdna_read=lambda wc: get_genome_starsolo_read(wc, "cdna"),
        bc_read=lambda wc: get_genome_starsolo_read(wc, "bc"),
        bc_1="assets/barcodes/bc1_list.txt",
        bc_2="assets/barcodes/bc2_list.txt",
        index=config["star_index"],
    output:
        bam=os.path.join(
            config["out_dir"], "mapped/{sample}_Aligned.sortedByCoord.out.bam"
        ),
        solo_dir=directory(os.path.join(config["out_dir"], "mapped/{sample}_Solo.out")),
        star_logs=os.path.join(config["out_dir"], "mapped/{sample}_Log.final.out"),
    params:
        out_prefix=lambda wc, output: output.bam.replace(
            "Aligned.sortedByCoord.out.bam", ""
        ),
        features=config["star"]["features"],
        limit_ram=lambda wc: int(0.8 * parse_size(config["memory"])),
    threads: config.get("threads", 4)
    log:
        os.path.join(config["out_dir"], "logs/starsolo_{sample}.log"),
    conda:
        "../envs/star.yaml"
    shell:
        """
        set -euo pipefail

        STAR \
            --genomeDir {input.index} \
            --readFilesIn {input.cdna_read} {input.bc_read} \
            --soloCBwhitelist {input.bc_1} {input.bc_2} \
            --runThreadN {threads} \
            --outFileNamePrefix {params.out_prefix} \
            --readFilesCommand zcat \
            --runDirPerm All_RWX \
            --outReadsUnmapped Fastx \
            --outSAMtype BAM SortedByCoordinate \
            --limitBAMsortRAM {params.limit_ram} \
            --outSAMattributes NH HI nM AS CR UR CB UB sS sQ sM GX GN \
            --outSAMunmapped Within \
            --alignIntronMax 1 \
            --outFilterMultimapScoreRange 0 \
            --outFilterMultimapNmax 10 \
            --outFilterScoreMinOverLread 0 \
            --outFilterMatchNminOverLread 0 \
            --outFilterMismatchNoverLmax 0.05 \
            --outFilterMatchNmin 15 \
            --soloType CB_UMI_Complex \
            --soloMultiMappers PropUnique EM \
            --soloFeatures {params.features} \
            --soloUMIdedup Exact \
            --soloCBposition 0_0_0_7 0_8_0_15 \
            --soloUMIposition 0_16_0_23 \
            --soloBarcodeReadLength 1 \
            --soloCBmatchWLtype EditDist_2 &> {log}
        """


rule format_starsolo:
    input:
        solo_dir=os.path.join(config["out_dir"], "mapped/{sample}_Solo.out"),
    output:
        summary=os.path.join(
            config["out_dir"], "mapped/{sample}_Solo.out/{sample}_Summary.csv"
        ),
        umi=os.path.join(
            config["out_dir"], "mapped/{sample}_Solo.out/{sample}_UMIperCellSorted.txt"
        ),
        barcodes=os.path.join(
            config["out_dir"], "mapped/{sample}_Solo.out/{sample}_Barcodes.stats"
        ),
        features=os.path.join(
            config["out_dir"], "mapped/{sample}_Solo.out/{sample}_Features.stats"
        ),
    log:
        os.path.join(config["out_dir"], "logs/format_starsolo_{sample}.log"),
    conda:
        "../envs/pandas.yaml"
    params:
        sample="{sample}",
        feature=PRIMARY_STAR_FEATURE,
    script:
        "../scripts/starsolo_to_multiqc.py"


rule samtools_stats:
    input:
        bam=os.path.join(
            config["out_dir"], "mapped/{sample}_Aligned.sortedByCoord.out.bam"
        ),
    output:
        stats=os.path.join(config["out_dir"], "mapped/stats/{sample}.stats"),
    params:
        extra="",
    log:
        os.path.join(config["out_dir"], "logs/samtools_stats_{sample}.log"),
    wrapper:
        "v3.13.3/bio/samtools/stats"
