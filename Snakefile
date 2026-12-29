configfile: "config/config.yaml"


from pathlib import Path

import pandas as pd

# Inputs and output directories
SAMPLES_TSV = config["samples"]
RESULTS = Path(config["results_dir"])
LOGS = Path(config["logs_dir"])

# Reference and databases
REFERENCE = config["reference"]
KRAKEN2_DB = config["databases"]["kraken2"]
CHECKM2_DB = config["databases"]["checkm2"]
AMRFINDER_DB = config["databases"]["amrfinderplus"]
MOBSUITE_DB = config["databases"]["mobsuite"]

# Organism and typing
ORGANISM = config["organism"]
KLEBORATE_PRESET = config["kleborate_preset"]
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
        [],
    output:
        [],
    log:
        [],
    threads: 1
    params:
        [],
    shell:
        ""


rule quast:
    input:
        [],
    output:
        [],
    log:
        [],
    threads: 1
    params:
        [],
    shell:
        ""


rule checkm2:
    input:
        [],
    output:
        [],
    log:
        [],
    threads: 1
    params:
        [],
    shell:
        ""


rule assembly_gate:
    input:
        [],
    output:
        [],
    log:
        [],
    threads: 1
    params:
        [],
    shell:
        ""


# ------------------------------------------------------------------------------
# Typing
# ------------------------------------------------------------------------------
rule mlst:
    input:
        [],
    output:
        [],
    log:
        [],
    threads: 1
    params:
        [],
    shell:
        ""


rule kleborate:
    input:
        [],
    output:
        [],
    log:
        [],
    threads: 1
    params:
        [],
    shell:
        ""


# ------------------------------------------------------------------------------
# AMR and plasmids
# ------------------------------------------------------------------------------
rule amrfinder:
    input:
        [],
    output:
        [],
    log:
        [],
    threads: 1
    params:
        [],
    shell:
        ""


rule mob_recon:
    input:
        [],
    output:
        [],
    log:
        [],
    threads: 1
    params:
        [],
    shell:
        ""


# ------------------------------------------------------------------------------
# Phylogeny
# ------------------------------------------------------------------------------
rule snippy:
    input:
        [],
    output:
        [],
    log:
        [],
    threads: 1
    params:
        [],
    shell:
        ""


rule snippy_core:
    input:
        [],
    output:
        [],
    log:
        [],
    threads: 1
    params:
        [],
    shell:
        ""


rule gubbins:
    input:
        [],
    output:
        [],
    log:
        [],
    threads: 1
    params:
        [],
    shell:
        ""


rule iqtree:
    input:
        [],
    output:
        [],
    log:
        [],
    threads: 1
    params:
        [],
    shell:
        ""


rule snp_dists:
    input:
        [],
    output:
        [],
    log:
        [],
    threads: 1
    params:
        [],
    shell:
        ""


# ------------------------------------------------------------------------------
# Reporting
# ------------------------------------------------------------------------------
rule isolate_summary:
    input:
        [],
    output:
        [],
    log:
        [],
    threads: 1
    params:
        [],
    shell:
        ""
