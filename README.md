# Analyses of captive marmoset genomes

## Fetch metadata
Fetches metadata from prime-seq and downloads reference genome.

```
snakemake -c 10 --snakefile meta.snake --printshellcmds --keep-going --rerun-incomplete
```

## Process VCF
Adds another layer of filters (e.g., sites with extreme DP or AB) and computes per sample quality statistics.

```
snakemake -c 20 --snakefile process_vcf.smk --configfile config/mcc_838_fixed.yaml --printshellcmds --keep-going --rerun-incomplete
```

## Coverage analyses
Computes per sample depth of coverage and mappability/callability masks

```
snakemake -c 12 --snakefile depth.snake --configfile config/mcc_838_fixed.yaml --printshellcmds --keep-going --rerun-incomplete
```

## Reference panel analyses
Runs the analyses on the reference panel.

```
snakemake -c 12 --snakefile reference_panel.smk --configfile config/mcc_838_fixed.yaml --printshellcmds --keep-going --rerun-incomplete --use-singularity --singularity-args "\"-B /mnt/scratch/rodrigmu/marmoset-analyses\""
```

## Ancestral states
Infers ancestral states given the 447-way mammalian HAL alignment.

```
snakemake -c 4 --snakefile polarize.smk --configfile config/mcc_838_fixed.yaml --printshellcmds --keep-going --rerun-incomplete --use-singularity --singularity-args "\"-B /mnt/scratch/rodrigmu/marmoset-analyses\""
```

## Imputation
Imputes lower coverage samples and computes concordance statistics.

```
snakemake -c 10 --snakefile glimpse.smk --configfile config/mcc_838_fixed.yaml --printshellcmds --keep-going --rerun-incomplete --use-singularity --singularity-args "\"-B /mnt/scratch/rodrigmu/marmoset-analyses\""
```

## Merged panel analyses
Makes a merged panel, with high coverage and imputed samples, and runs analyses.

```
snakemake -c 6 --snakefile analyses.smk --configfile config/mcc_838_fixed.yaml --printshellcmds --keep-going --rerun-incomplete
```

## De-novo mutation rates
Identifies de-novo mutations in trios.

```
snakemake -c 28 --snakefile dnm.smk --configfile config/mcc_838_fixed.yaml --printshellcmds --keep-going --rerun-incomplete
```

Later on, run the `dnms.ipynb` Jupyter Notebook to compute rates and make figures

## ANGSD analyses
ANGSD analyses on low-coverage Brazil samples + down sampled MCC samples.

```
snakemake -c 10 --snakefile angsd.smk --printshellcmds --rerun-incomplete --keep-going
```
