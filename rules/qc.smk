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
