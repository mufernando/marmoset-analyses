import sgkit

mcc_tables = ["data/meta/pedigree.tsv", "data/meta/genomics.tsv"]


rule all:
    input: mcc_tables

rule fetch_mcc_tables:
    output: mcc_tables
    shell:
        "Rscript scripts/fetch_mcc_tables.R {output[0]} {output[1]}"
