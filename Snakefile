import sgkit

mcc_tables = ["data/meta/pedigree.tsv", "data/meta/genomics.tsv"]
ped_plot = ["output/pedigrees/plotted_pedigrees.ipynb"]


rule all:
    input: mcc_tables + ped_plot

rule fetch_mcc_tables:
    output: mcc_tables
    shell:
        "Rscript scripts/fetch_mcc_tables.R {output[0]} {output[1]}"

rule run_ped_ipynb:
    input: mcc_tables
    output: "output/pedigrees/plotted_pedigrees.ipynb"
    shell:
        "papermill scripts/plot_pedigrees.ipynb {output[0]}"