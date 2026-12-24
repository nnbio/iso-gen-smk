configfile: "config/config.yaml"


include: "rules/common.smk"
include: "rules/qc.smk"


# include: "rules/assembly.smk"
# include: "rules/typing.smk"
# include: "rules/amr.smk"
# include: "rules/phylo.smk"
# include: "rules/report.smk"


rule all:
    input:
        expand(
            RESULTS / "qc" / "{sample}" / "{sample}_species_call.tsv", sample=SAMPLES
        ),
