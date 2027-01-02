from pathlib import Path

import pandas as pd

if "samples" not in config:
    raise ValueError(
        "No config file provided. Use a pixi task "
        "(pixi run dry/test/full) or pass --configfile."
    )

# Inputs and output directories
SAMPLES_TSV = config["samples"]
RESULTS = Path(config["results_dir"])
LOGS = Path(config["logs_dir"])

# Databases
KRAKEN2_DB = config["databases"]["kraken2"]
CHECKM2_DB = config["databases"]["checkm2"]
AMRFINDER_DB = config["databases"]["amrfinderplus"]
MOBSUITE_DB = config["databases"]["mobsuite"]

# Organism and typing
ORGANISM = config.get("organism")
GENOME_SIZE = config["genome_size"]
BRACKEN_READ_LENGTH = config["bracken_read_length"]

# QC thresholds
MIN_SPECIES_FRACTION = config["thresholds"]["min_species_fraction"]
MIN_COMPLETENESS = config["thresholds"]["min_completeness"]
MAX_CONTAMINATION = config["thresholds"]["max_contamination"]

# Phylogeny
IQTREE_MODEL = config["phylogeny"]["iqtree_model"]
IQTREE_BOOTSTRAPS = config["phylogeny"]["iqtree_bootstraps"]
TRANSMISSION_SNP_THRESHOLD = config["phylogeny"]["transmission_snp_threshold"]

# Resources
THREADS = config["resources"]["threads"]
RAM_GB = config["resources"]["ram_gb"]


# Samples
def read_samples():
    return pd.read_csv(SAMPLES_TSV, sep="\t", dtype=str).set_index("sample")


samples = read_samples()
SAMPLES = samples.index.tolist()


def get_r1(wildcards):
    return samples.loc[wildcards.sample, "r1"]


def get_r2(wildcards):
    return samples.loc[wildcards.sample, "r2"]


rule all:
    input:
        expand(
            RESULTS / "qc" / "{sample}" / "{sample}_species_call.tsv", sample=SAMPLES
        ),
        expand(
            RESULTS / "assembly_qc" / "{sample}" / "{sample}_assembly_gate.tsv",
            sample=SAMPLES,
        ),
        expand(
            RESULTS / "quast" / "{sample}" / "report.tsv",
            sample=SAMPLES,
        ),
        expand(RESULTS / "mlst" / "{sample}" / "{sample}_mlst.tsv", sample=SAMPLES),
        expand(
            RESULTS / "amrfinder" / "{sample}" / "{sample}_amrfinder.tsv",
            sample=SAMPLES,
        ),


# ------------------------------------------------------------------------------
# QC
# ------------------------------------------------------------------------------
rule fastp:
    input:
        r1=get_r1,
        r2=get_r2,
    output:
        r1=RESULTS / "qc" / "{sample}" / "{sample}_R1.trimmed.fastq.gz",
        r2=RESULTS / "qc" / "{sample}" / "{sample}_R2.trimmed.fastq.gz",
        json=RESULTS / "qc" / "{sample}" / "{sample}_fastp.json",
        html=RESULTS / "qc" / "{sample}" / "{sample}_fastp.html",
    log:
        LOGS / "qc" / "{sample}_fastp.log",
    threads: THREADS
    shell:
        """
        (
            fastp \
                --in1 {input.r1} \
                --in2 {input.r2} \
                --out1 {output.r1} \
                --out2 {output.r2} \
                --json {output.json} \
                --html {output.html} \
                --detect_adapter_for_pe \
                --thread {threads}
        ) >{log} 2>&1
        """


rule kraken2:
    input:
        r1=RESULTS / "qc" / "{sample}" / "{sample}_R1.trimmed.fastq.gz",
        r2=RESULTS / "qc" / "{sample}" / "{sample}_R2.trimmed.fastq.gz",
    output:
        report=RESULTS / "qc" / "{sample}" / "{sample}_kraken2.report",
    log:
        LOGS / "qc" / "{sample}_kraken2.log",
    threads: THREADS
    params:
        kraken2_db=KRAKEN2_DB,
    shell:
        """
        (
            kraken2 \
                --db {params.kraken2_db} \
                --threads {threads} \
                --paired \
                --report {output.report} \
                --output /dev/null \
                {input.r1} {input.r2}
        ) >{log} 2>&1
        """


rule bracken:
    input:
        report=RESULTS / "qc" / "{sample}" / "{sample}_kraken2.report",
    output:
        report=RESULTS / "qc" / "{sample}" / "{sample}_bracken.tsv",
    log:
        LOGS / "qc" / "{sample}_bracken.log",
    threads: THREADS
    params:
        kraken2_db=KRAKEN2_DB,
        read_length=BRACKEN_READ_LENGTH,
    shell:
        """
        (
            bracken \
                -d {params.kraken2_db} \
                -r {params.read_length} \
                -l S \
                -i {input.report} \
                -o {output.report}
        ) >{log} 2>&1
        """


rule species_gate:
    input:
        report=RESULTS / "qc" / "{sample}" / "{sample}_bracken.tsv",
    output:
        report=RESULTS / "qc" / "{sample}" / "{sample}_species_call.tsv",
    log:
        LOGS / "qc" / "{sample}_species_gate.log",
    params:
        min_fraction=MIN_SPECIES_FRACTION,
    shell:
        """
        (
            sort -t$'\t' -g -r -k7 {input.report} \
                | head -1 \
                | awk -v s="{wildcards.sample}" -v min={params.min_fraction} -F'\t' \
                    '{{ print s "\t" $1 "\t" $7 "\t" ($7 >= min ? "PASS" : "FAIL_MIXED") }}' \
                    >{output.report}
        ) >{log} 2>&1
        """


# ------------------------------------------------------------------------------
# Assembly
# ------------------------------------------------------------------------------
rule shovill:
    input:
        r1=RESULTS / "qc" / "{sample}" / "{sample}_R1.trimmed.fastq.gz",
        r2=RESULTS / "qc" / "{sample}" / "{sample}_R2.trimmed.fastq.gz",
    output:
        a=RESULTS / "shovill" / "{sample}/contigs.fa",
    log:
        LOGS / "shovill" / "{sample}.log",
    threads: THREADS
    params:
        outdir=lambda wc: RESULTS / "shovill" / wc.sample,
        ram=RAM_GB,
        gsize=GENOME_SIZE,
    shell:
        """
        (
            shovill \
                --outdir {params.outdir} \
                --R1 {input.r1} \
                --R2 {input.r2} \
                --gsize {params.gsize} \
                --cpus {threads} \
                --ram {params.ram} \
                --minlen 200 \
                --mincov 2 \
                --force
        ) >{log} 2>&1
        """


rule quast:
    input:
        a=RESULTS / "shovill" / "{sample}/contigs.fa",
    output:
        o=RESULTS / "quast" / "{sample}" / "report.tsv",
    log:
        LOGS / "quast" / "{sample}.log",
    threads: THREADS
    params:
        outdir=lambda wc: RESULTS / "quast" / wc.sample,
    shell:
        """
        (
            quast.py \
                {input.a} \
                --threads {threads} \
                --output-dir {params.outdir}
        ) >{log} 2>&1
        """


rule checkm2:
    input:
        a=RESULTS / "shovill" / "{sample}/contigs.fa",
    output:
        out=RESULTS / "assembly_qc" / "{sample}" / "checkm2" / "quality_report.tsv",
    log:
        LOGS / "assembly_qc" / "{sample}_checkm2.log",
    threads: THREADS
    params:
        outdir=lambda wc: RESULTS / "assembly_qc" / wc.sample / "checkm2",
        db=CHECKM2_DB,
    shell:
        """
        (
            checkm2 predict \
                --input {input.a} \
                --output-directory {params.outdir} \
                --extension .fa \
                --threads {threads} \
                --force \
                --database_path {params.db}
        ) >{log} 2>&1
        """


rule assembly_gate:
    input:
        report=RESULTS / "assembly_qc" / "{sample}" / "checkm2" / "quality_report.tsv",
    output:
        report=RESULTS / "assembly_qc" / "{sample}" / "{sample}_assembly_gate.tsv",
    log:
        LOGS / "assembly_qc" / "{sample}_assembly_gate.log",
    params:
        min_completeness=MIN_COMPLETENESS,
        max_contamination=MAX_CONTAMINATION,
    shell:
        """
        (
            awk -v s="{wildcards.sample}" \
                -v minc={params.min_completeness} \
                -v maxc={params.max_contamination} -F'\t' \
                'NR > 1 {{ print s "\t" $2 "\t" $3 "\t" (($2 >= minc && $3 <= maxc) ? "PASS" : "FAIL_QC") }}' \
                {input.report} >{output.report}
        ) >{log} 2>&1
        """


# ------------------------------------------------------------------------------
# Typing
# ------------------------------------------------------------------------------
rule mlst:
    input:
        a=RESULTS / "shovill" / "{sample}/contigs.fa",
    output:
        tsv=RESULTS / "mlst" / "{sample}" / "{sample}_mlst.tsv",
    log:
        LOGS / "mlst" / "{sample}_mlst.log",
    threads: 4
    shell:
        """
        (
            mlst \
                --threads {threads} \
                {input.a} >{output.tsv}
        ) >{log} 2>&1
        """


# ------------------------------------------------------------------------------
# AMR and plasmids
# ------------------------------------------------------------------------------
rule amrfinder:
    input:
        a=RESULTS / "shovill" / "{sample}/contigs.fa",
    output:
        tsv=RESULTS / "amrfinder" / "{sample}" / "{sample}_amrfinder.tsv",
    log:
        LOGS / "amrfinder" / "{sample}_amrfinder.log",
    threads: 4
    shell:
        """
        (
            amrfinder \
                --nucleotide {input.a} \
                --plus \
                --threads {threads} \
                --output {output.tsv}
        ) >{log} 2>&1
        """


# rule mob_recon:
#     input:
#         [],
#     output:
#         [],
#     log:
#         [],
#     threads: 1
#     params:
#         [],
#     shell:
#         ""


# # ------------------------------------------------------------------------------
# # Phylogeny
# # ------------------------------------------------------------------------------
# rule snippy:
#     input:
#         [],
#     output:
#         [],
#     log:
#         [],
#     threads: 1
#     params:
#         [],
#     shell:
#         ""


# rule snippy_core:
#     input:
#         [],
#     output:
#         [],
#     log:
#         [],
#     threads: 1
#     params:
#         [],
#     shell:
#         ""


# rule gubbins:
#     input:
#         [],
#     output:
#         [],
#     log:
#         [],
#     threads: 1
#     params:
#         [],
#     shell:
#         ""


# rule iqtree:
#     input:
#         [],
#     output:
#         [],
#     log:
#         [],
#     threads: 1
#     params:
#         [],
#     shell:
#         ""


# rule snp_dists:
#     input:
#         [],
#     output:
#         [],
#     log:
#         [],
#     threads: 1
#     params:
#         [],
#     shell:
#         ""

# # ------------------------------------------------------------------------------
# # QC Aggregation
# # ------------------------------------------------------------------------------

# rule multiqc:
#     input:
#         [],
#     output:
#         [],
#     log:
#         [],
#     threads: 1
#     params:
#         [],
#     shell:
#         ""

# # ------------------------------------------------------------------------------
# # Reporting
# # ------------------------------------------------------------------------------
# rule isolate_summary:
#     input:
#         [],
#     output:
#         [],
#     log:
#         [],
#     threads: 1
#     params:
#         [],
#     shell:
#         ""
