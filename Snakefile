import sgkit

mcc_tables = ["data/meta/demography.tsv", "data/meta/genomics.tsv"]
prime_tables = ["data/meta/prime_subjects.tsv", "data/meta/prime_gvcfs.tsv"]
ped_plot = ["output/pedigrees/plotted_pedigrees.ipynb"]


rule all:
    input: mcc_tables + prime_tables + ped_plot

rule fetch_mcc_tables:
    input: "scripts/fetch_mcc_tables.R"
    output: mcc_tables
    shell:
        "Rscript scripts/fetch_mcc_tables.R {output[0]} {output[1]}"

rule fetch_prime_tables:
    input: "scripts/fetch_prime_tables.R"
    output: prime_tables
    shell:
        "Rscript scripts/fetch_prime_tables.R {output[0]} {output[1]}"

rule run_ped_ipynb:
    input: mcc_tables[0], mcc_tables[1], prime_tables[0], "scripts/plot_pedigrees.ipynb"
    output: "output/pedigrees/plotted_pedigrees.ipynb"
    shell:
        "papermill scripts/plot_pedigrees.ipynb {output[0]} -p path_ped_tsv {input[0]} -p path_genomics_tsv {input[1]} -p path_prime_ped_tsv {input[2]}"