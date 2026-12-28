# Analyses of captive marmoset genomes

**Author:** Murillo Fernando Rodrigues
Computational Biologist — Division of Genetics, Oregon National Primate Research Center, Oregon Health & Science University
[rodrigmu@ohsu.edu](mailto:rodrigmu@ohsu.edu) · [m-rodrigues.me](https://m-rodrigues.me)

Population genomic analyses of ~800 captive common marmosets (*Callithrix jacchus*) done as part of the Marmoset Coordinating Center (MCC) at OHSU.
The pipeline covers variant calling QC, population structure, demographic history, recombination, functional annotation, de novo mutation rates, and imputation of low-coverage samples.

All workflows are implemented in [Snakemake](https://snakemake.readthedocs.io/) and should be run in the order described below.

---

## Table of contents

1. [Prerequisites](#prerequisites)
2. [Configuration](#configuration)
3. [Workflow order](#workflow-order)
4. [Fetch metadata](#1-fetch-metadata)
5. [Process VCF](#2-process-vcf)
6. [Coverage analyses](#3-coverage-analyses)
7. [Reference panel analyses](#4-reference-panel-analyses)
8. [Ancestral states](#5-ancestral-states)
9. [Imputation](#6-imputation)
10. [Merged panel analyses](#7-merged-panel-analyses)
11. [De-novo mutation rates](#8-de-novo-mutation-rates)
12. [ANGSD analyses](#9-angsd-analyses)
13. [Sample membership table](#10-sample-membership-table)
14. [Admixture history modeling](#11-admixture-history-modeling)
15. [Scripts](#scripts)
16. [Jupyter notebooks](#jupyter-notebooks)
17. [Output directory structure](#output-directory-structure)

---

## Prerequisites

### Conda environments

The main environment is defined in `environment.yml` (env name: `marmoset`). It includes ~85 dependencies across bioinformatics, data science, and visualization (including `r-survival` and `rpy2` for Cox survival analyses):

```bash
conda env create -f environment.yml
conda activate marmoset
```

A separate environment is needed for `dadi` demographic inference:

```bash
conda env create -f dadi_env.yml
conda activate dadi-cli-cpu
```

### Admixture modeling submodule (`pixi`)

The `admix_modeling/` directory is a git submodule (`nspope/marmoset-introgression`) managed with [pixi](https://pixi.sh/). Initialize it when cloning or updating the repository:

```bash
git submodule update --init
cd admix_modeling && pixi install
```

Computing two-locus LD statistics from data and running the simulation check require a CUDA-capable GPU (see [Admixture history modeling](#11-admixture-history-modeling)).

### Singularity containers

Three Singularity containers are required for specific workflow steps (see `containers.sh`):

| Container | Source | Used by |
|-----------|--------|---------|
| `cactus.sif` | `quay.io/comparative-genomics-toolkit/cactus:v2.9.3` | `polarize.smk` (HAL liftover tools) |
| `glimpse.sif` | `ghcr.io/odelaneau/glimpse:latest` | `glimpse.smk` (GLIMPSE v1.1.1) |
| `sift4g_db.sif` | SIFT4G genomic database | `reference_panel.smk`, `polarize.smk` |

### Key external tools

Most tools are installed via conda. Notable used tools include:

- **Variant processing:** GATK4, bcftools, picard, vcfanno
- **Coverage:** mosdepth, GenMap
- **Phasing:** Eagle
- **Relatedness & structure:** IBIS, KING, ADMIXTURE, plink/plink2
- **Demography:** SMC++ (Docker: `docker://terhorst/smcpp:latest`), GONE, dadi-cli
- **Recombination:** pyrho
- **Functional annotation:** SIFT4G
- **ROH:** GARLIC; PLINK `--homozyg` on the reference panel (`reference_panel.smk`, feeds the low-FROH SMC++ groups)
- **Low-coverage analyses:** ANGSD, PCAngsd, NGSadmix
- **Other:** igv-reports, bedtools, bedops, samtools

### Data requirements

- Raw joint-called VCF (~800 samples)
- Per-sample BAM/CRAM files and their indices
- Access to MCC and PRIME-seq LabKey servers at OHSU (for metadata fetching)

---

## Configuration

The main configuration file is `config/mcc_838_fixed.yaml`. Key fields:

| Field | Description |
|-------|-------------|
| `name` | Run identifier (e.g., `mcc-838-fixed`) |
| `vcf_path` | Path to the raw joint-called VCF |
| `outgroup_vcf_path` | Path to the outgroup species VCF |
| `processing_path` | Output directory for VCF processing (`output/processing`) |
| `processed_vcf_path` | Path to the hard-filtered, genotype-masked VCF |
| `processed_filtered_vcf_path` | Same as above with allele balance filtering applied |

Additional configs for combined datasets:

- `config/mcc_and_joanna.yaml` — MCC reference panel + Brazil low-coverage *C. jacchus*
- `config/mcc_and_t2t.yaml` — MCC reference panel + T2T + Brazil samples

---

## Workflow order

The workflows should be executed in this order, as later steps depend on outputs from earlier ones:

```
meta.snake ─► process_vcf.smk ─► depth.snake ─► reference_panel.smk ─► polarize.smk
                                                        │                     │
                                                        ▼                     ▼
                                                   glimpse.smk ──► analyses.smk ──► dnm.smk
                                                                                     │
                                                                                     ▼
                                                                                dnms.ipynb

angsd.smk (independent — requires only BAM/CRAMs and metadata)
admix_modeling/ (independent pixi submodule — requires wild-panel GLs and colony calls)
```

Once the workflows above have run, `scripts/build_sample_membership_table.py` collates their
sample lists into a single per-individual table — see
[Sample membership table](#10-sample-membership-table).

---

## 1. Fetch metadata

Downloads the calJac4 reference genome and annotations from UCSC, computes genome-wide mappability masks, and fetches colony metadata from MCC/PRIME-seq LabKey servers.

**Key steps:**

- Downloads calJac4 FASTA, chromosome sizes, and repeat-masked FASTA from UCSC
- Computes k=150 mappability with **GenMap**; filters to uniquely mappable regions (mappability ≥ 1) and merges intervals within 100 bp
- Identifies low-complexity regions with **sdust**
- Downloads CpG island annotations and ncbiRefSeq GTF from UCSC
- Fetches MCC colony demographics, genomics datasets, and full demographics via R scripts (`scripts/fetch_mcc_tables.R`, `scripts/fetch_prime_tables.R`)
- Pulls dated MCC colony snapshots — demographics, full weight histories, and departures (`data/meta/mcc_{demography,weights,departures}_<date>.tsv`, currently `20261214`) — with server-side row-count verification (`scripts/fetch_mcc_demography.R`)
- Links sample IDs to BAM/CRAM and GVCF file paths
- Plots pedigree structures via Jupyter notebook
- Additional tracked metadata and external reference tables live in `data/` and `data/meta/`: curated high-impact variants (`high_impact_mutations.tsv`), ClinGen gene curations (`ClinGen_gene_curation_list_GRCh38_20261214.tsv`), sampling ages (`age_at_sampling.tsv`), marmoset and human genic RVIS tables (`marm_rvis_20261214.tsv`, `human_genic_rvis_subrvis_20261214.tsv`), MIT crossover intervals (`data/MIT_COs_810MCC.tsv`), and Brazil biome/map shapefiles (`Brazil_biomes.*`, `data_0.*`)

**Outputs:** `data/ref/` (reference genome, mappability, CpG, GTF), `data/meta/` (sample tables, pedigrees)

```bash
snakemake -c 10 --snakefile meta.snake --printshellcmds --keep-going --rerun-incomplete
```

---

## 2. Process VCF

Applies multi-step quality filters to the raw joint-called VCF and computes per-sample variant statistics.

**Filtering steps (in order):**

1. **Sample removal** — removes known problematic samples
2. **INFO quantile computation** — computes DP and ExcessHet quantiles for threshold calibration
3. **GATK site-level hard filters** — `VariantFiltration` with: QD ≥ 2, FS ≤ 60, SOR ≤ 3, MQ ≥ 40, ReadPosRankSum ≥ −8, MQRankSum ≥ −12.5
4. **Genotype masking** — sets genotypes to missing where GQ or DP fall below thresholds
5. **Allele balance annotation** — computes a Phred-scaled beta-binomial p-value across heterozygous samples (`scripts/annotate_with_ab.py`); flags sites with extreme deviation (`ExtremeAB` filter)
6. **Hard filtering** — removes sites failing any of the above filters
7. **Per-sample QC** — computes VAF distributions (`scripts/get_vaf_metrics.py`), bcftools stats, and per-sample variant counts

The pipeline scatters by chromosome chunks for parallelism via GATK's interval system.

**Outputs:** `output/processing/` (filtered VCFs, quantile stats, VAF metrics, per-sample counts)

```bash
snakemake -c 20 --snakefile process_vcf.smk --configfile config/mcc_838_fixed.yaml --printshellcmds --keep-going --rerun-incomplete
```

---

## 3. Coverage analyses

Computes per-sample depth of coverage and defines callable regions for downstream analyses.

**Key steps:**

- **Per-sample depth** — runs **mosdepth** (MAPQ ≥ 20, quantized depth bins) on each BAM/CRAM; generates interactive HTML coverage plots (`scripts/plot_mosdepth.py`)
- **Coverage classification** — samples with < 10× mean depth are classified as low-coverage; > 20× as high-coverage
- **Callable regions from GVCFs** — for each sample, extracts callable intervals (DP ≥ 5/10/15, GQ ≥ 15, DP < 3× mean) from the GVCF using `scripts/gvcf_to_bed.awk`
- **Multi-sample intersection** — intersects callable BEDs across all samples, requiring ≥ 650 samples to pass at each position; creates a consensus callable mask
- **Combined mask** — intersects callable mask with GenMap mappability mask to produce a final `mappable.callable.bed`

Callable masks are used by the de novo mutation pipeline and other downstream analyses.

**Outputs:** `output/mosdepth/` (depth statistics), `output/callable/` (per-sample and consensus callable BEDs)

```bash
snakemake -c 12 --snakefile depth.snake --configfile config/mcc_838_fixed.yaml --printshellcmds --keep-going --rerun-incomplete
```

---

## 4. Reference panel analyses

Constructs a phased reference panel from high-coverage, non-chimeric samples and runs a comprehensive suite of population genetic analyses. This is the largest workflow (~65 rules).

**Phasing & panel construction:**

- Splits the processed VCF by chromosome, filters to biallelic SNPs (MAC ≥ 1)
- Identifies high-coverage, non-chimeric samples from metadata
- Phases with **Eagle** using pyrho-estimated genetic maps

**Relatedness & population structure:**

- **IBIS** — identity-by-descent segment detection and kinship coefficients
- **KING** — robust kinship estimation
- **PCA** — principal component analysis via plink2
- **ADMIXTURE** — unsupervised ancestry estimation with cross-validation (K = 1–8)

**Demographic history:**

- **SMC++** — piecewise-constant population size history (mutation rate μ = 5 × 10⁻⁹); runs per-population with distinguished lineages via Docker container. Groups are `cluster-N` (PCA cluster ∩ unrelated), `pop-NAME` (`recoded_source` ∩ unrelated), `lowrohNNN-cluster-N` (a PCA cluster restricted to FROH < NNN/1000), `noTYPE-cluster-N` (a `sample_type` excluded), and `nosingM-cluster-N` (samples above M x the cluster's median singleton count dropped; these inflate the recent-epoch Ne). Each group uses the 5 highest-depth samples as distinguished lineages over chr1–chr5
- **GONE** — linkage-disequilibrium-based effective population size estimation
- **dadi** — demographic model fitting via the site frequency spectrum (requires separate `dadi-cli-cpu` conda environment)

**Recombination:**

- **pyrho** — population-scaled recombination rate estimation with SMC++-informed demography; produces genetic maps consumed by Eagle

**Functional annotation:**

- **SIFT4G** — predicts functional impact of missense variants using the SIFT4G Singularity container

**Diversity & differentiation:**

- Per-sample and windowed **heterozygosity** (`scripts/windowed_heterozygosity.py`)
- **FST** — Hudson's estimator via plink2, computed between colony-source clusters
- Conversion to **Zarr** format for efficient downstream computation

**Outputs:** `output/refpanel/` (all reference panel results), `output/eagle/` (phased VCFs), `output/sweepfinder/` (sweep scan results)

```bash
snakemake -c 12 --snakefile reference_panel.smk --configfile config/mcc_838_fixed.yaml --printshellcmds --keep-going --rerun-incomplete --use-singularity --singularity-args "\"-B /mnt/scratch/rodrigmu/marmoset-analyses\""
```

---

## 5. Ancestral states

Infers the ancestral allele at each SNP and annotates the VCF for downstream polarized analyses.

**447-way HAL alignment:**

- Downloads the 447-way mammalian Cactus progressive alignment in HAL format
- Lifts over marmoset SNP coordinates to the reconstructed primate ancestor using `halLiftover` (via `cactus.sif`)
- Inverts lifted BED intervals back onto reference coordinates and infers each ancestral contig's strand orientation (`+`/`-`/`.`) with `scripts/invert_lifted_bed.py` (`invert_bed`), so ancestral bases on minus-strand contigs are complemented accurately
- Extracts ancestral sequences from the ancestor genome with `hal2fasta`
- Annotates the VCF with an `AA` (ancestral allele) INFO field (`scripts/add_ancestral_states.py`)

**Downstream:**

- Generates folded and unfolded site frequency spectra with **dadi-cli**
- Annotates variants with predicted functional impact using **SIFT4G**

**Outputs:** `output/ancestral*/` (polarizable site lists, ancestral FASTA, annotated VCFs, SFS, SIFT annotations)

```bash
snakemake -c 4 --snakefile polarize.smk --configfile config/mcc_838_fixed.yaml --printshellcmds --keep-going --rerun-incomplete --use-singularity --singularity-args "\"-B /mnt/scratch/rodrigmu/marmoset-analyses\""
```

---

## 6. Imputation

Imputes genotypes for low-coverage samples using **GLIMPSE v1.1.1** and evaluates imputation accuracy via leave-one-out concordance.

**Key steps:**

1. **Test set selection** — holds out a subset of high-coverage individuals for concordance evaluation
2. **Downsampling** — downsamples held-out individuals to ~4× coverage with samtools
3. **Genotype likelihoods** — computes GLs at reference panel variable sites using `bcftools mpileup/call`
4. **Chunking** — splits chromosomes into overlapping chunks with `GLIMPSE_chunk`
5. **Imputation** — runs `GLIMPSE_phase` per chunk using the Eagle-phased reference panel and a generic 1 cM/Mb genetic map
6. **Ligation** — joins imputed chunks with `GLIMPSE_ligate` and samples haplotypes with `GLIMPSE_sample`
7. **Concordance** — evaluates imputation accuracy (r² vs. MAF) against the full-coverage truth set using `GLIMPSE_concordance`; plots results via `scripts/plot_glimpse_concordance.py` (`-i`/`-o`/`-l`, with `--combine` to draw multiple concordance curves as stacked panels in a single figure)

All GLIMPSE tools run inside the `glimpse.sif` Singularity container.

**Outputs:** `output/glimpse/` (imputed VCFs per chromosome, concordance results, concordance plots,
`imputed_samples_{name}.txt` — the imputed sample list, consumed by the [sample membership table](#10-sample-membership-table))

```bash
snakemake -c 10 --snakefile glimpse.smk --configfile config/mcc_838_fixed.yaml --printshellcmds --keep-going --rerun-incomplete --use-singularity --singularity-args "\"-B /mnt/scratch/rodrigmu/marmoset-analyses\""
```

---

## 7. Merged panel analyses

Merges the phased reference panel with GLIMPSE-imputed low-coverage samples, trio samples, and chimeric high-coverage samples into a unified dataset for population-wide analyses.

**Panel merging:**

- Extracts sample lists for each category (reference panel, trios, sister species, chimeric high-coverage)
- Merges per-chromosome VCFs with `bcftools merge`, retaining biallelic SNPs

**Relatedness & structure:**

- **IBIS** — IBD segment detection and kinship coefficients on the full merged panel
- **KING** — kinship estimation across all samples
- **PCA** — principal component analysis via plink2

**Differentiation & inbreeding:**

- **FST** — Hudson's estimator between colony-source clusters via plink2
- **GARLIC** — runs-of-homozygosity detection for inbreeding assessment

**Diversity:**

- **scikit-allel** — computes nucleotide diversity (π), absolute divergence (dxy), and other summary statistics from Zarr arrays via Jupyter notebooks (`scripts/diversity_stats_from_zarr.ipynb`)
- Generates **bedGraph** tracks for genome browser visualization

**Format conversion:**

- Converts per-chromosome VCFs to **Zarr** format via `vcf2zarr` for efficient array-based computation

**High-impact / pLoF variants:**

- **Genotype extraction** (`get_high_impact_genotypes`) — extracts and normalizes (`bcftools norm -m-any`) per-sample genotypes at `data/meta/high_impact_mutations.tsv` loci from the processed filtered VCF
- **pLoF filtering** (`annotate_high_impact_variants`) — flags canonical predicted loss-of-function variants (`pLoF`: stop-gained, frameshift, canonical splice donor/acceptor) and stop-gained/frameshift variants in the transcript's last exon (`last_exon`)
- **Carrier tabulation** (`tabulate_high_impact_carriers`) — joins ClinGen haploinsufficiency scores (`ClinGen_gene_curation_list_GRCh38_20261214.tsv`), OMIM recessive disease annotations, and sequencing QC stats (`average_depth > 10`, non-VAF-outlier cohort) to compute per-variant `strict_plof`, `rare` (cohort AF ≤ 5%), and cohort allele/homozygote counts (consumed by `scripts/compare_plof_phenotypes.ipynb`)

**Outputs:** `output/mergedpanel/` (merged VCFs, plink files, IBIS/KING results, PCA, FST, GARLIC ROH, diversity stats, bedGraphs, Zarr arrays), `output/high_impact/` (`genotypes_{name}.tsv.gz`, `high_impact_mutations_filters_{name}.tsv`, `variants_{name}.tsv`)

```bash
snakemake -c 6 --snakefile analyses.smk --configfile config/mcc_838_fixed.yaml --printshellcmds --keep-going --rerun-incomplete
```

---

## 8. De-novo mutation rates

Identifies de novo mutations (DNMs) in validated trios using a multi-method approach with stringent cascading filters.

**Variant calling:**

- Calls variants per trio with `bcftools mpileup` + `bcftools call` from BAM/CRAMs

**DNM detection:**

- Runs `bcftools +trio-dnm2` with four complementary methods: `fdng`, `dng`, `dnm2`, and `naive`
- Each method assigns a de novo probability score used for filtering

**Cascading filters (in order):**

1. **Cluster removal** — discards SNPs within 10 bp of each other (`scripts/discard_snp_clusters.py`)
2. **Callability** — retains only sites in the trio's intersection callable BED
3. **Mappability** — retains only sites in the mappable mask
4. **Heterozygous-only** — keeps only heterozygous calls in the proband
5. **VAF filter** — filters on variant allele frequency
6. **Allelic depth** — filters on reference and alternate read depths
7. **High-MAC exclusion** — removes sites with high minor allele count in the full cohort (likely inherited variants missed by the caller)

**Phasing & validation:**

- **Read-backed phasing** — assigns parent-of-origin to each DNM using nearby phased heterozygous sites and read-pair information (`scripts/phase_my_denovos.py`)
- **POOHA phasing** — a second, independent parent-of-origin call per DNM, run on a ±5 kb window of the trio callset around each DNM and joined back onto the DNM set (`scripts/pooha.py`, after [POOHA](https://github.com/besenbacher/POOHA)). Reported as `P`/`M`/`U` so it can be compared against the `scripts/phase_my_denovos.py` calls.
- **IGV reports** — generates interactive IGV HTML reports for visual inspection of candidate DNMs

**False negative rate:**

- Estimates FNR by computing the expected number of heterozygous sites in the proband that are missed by the callability and quality filters

**Outputs:** `output/dnms/` (filtered DNM VCFs per trio/method, phased DNMs from both phasers — `phased_dnms_*.tsv` and `pooha_dnms_*.tsv`, IGV reports, FNR estimates, callability coverage)

```bash
snakemake -c 28 --snakefile dnm.smk --configfile config/mcc_838_fixed.yaml --printshellcmds --keep-going --rerun-incomplete
```

Run the `dnms.ipynb` Jupyter notebook afterwards to compute per-generation mutation rates and produce figures.

---

## 9. ANGSD analyses

Genotype-likelihood-based analyses for low-coverage Brazil samples combined with downsampled MCC samples, using **ANGSD**. This workflow runs independently of the main pipeline and only requires BAM/CRAMs and metadata.

**Key steps:**

- **Downsampling** — downsamples MCC BAMs to ~4× coverage with samtools to match the coverage of Brazil samples
- **Genotype likelihoods** — computes per-chromosome genotype likelihoods in BEAGLE format with ANGSD (`-GL 1 -doGlf 2`)
- **Population structure:**
  - **fastmixture** — fast admixture analysis from raw SNP calls
  - **NGSadmix** — unsupervised admixture estimation from genotype likelihoods
  - **PCAngsd** — PCA from genotype likelihoods (no genotype calling required)
- **Differentiation & introgression:**
  - Per-population site allele frequency (SAF) estimation with ANGSD
  - 2D site frequency spectrum estimation with `realSFS`
  - Pairwise **FST** between populations using `realSFS fst`
  - **D-statistics (ABBA-BABA)** — runs `angsd -doAbbababa2` per chromosome (`dstat_chrom`), concatenates autosomes (`dstat_concat`), and computes observed and transition-removed D-statistics via `scripts/estAvgError.R` (`dstat_dstat`)

**Outputs:** `output/angsd_newest/` (genotype likelihoods, plink files, fastmixture/NGSadmix results, PCA, SAF, 2D SFS, pairwise FST, `dstat/` ABBA-BABA results)

```bash
snakemake -c 10 --snakefile angsd.smk --printshellcmds --rerun-incomplete --keep-going
```

---

## 10. Sample membership table

Collates every sample list scattered across `output/` into one per-individual table, so that
"which animals went into analysis X?" can be answered from a single file. The script computes
nothing itself — it only reads lists that the workflows above have already written — so it is
run last.

**Universe:** the MCC_838 joint-call samples, plus Joanna's Brazil samples
(`data/meta/joanna_metadata.tsv`), plus the two T2T assembly individuals (Baguette, Maisie).
Sample IDs are normalised before matching: `NEX1_` → `NEX1-`, and 4-digit MCC IDs are
zero-padded to 5 digits so the bare `MCC1199` in the MCC_838 VCF header collapses onto the
canonical `MCC01199`.

**Inputs** (one column per sample set):

| Column(s) | Source file | Written by |
|-----------|-------------|------------|
| `in_mcc838_vcf` | `output/vcfs/samples_{name}.tsv` | `process_vcf.smk` |
| `high_coverage`, `low_coverage` | `output/mosdepth/{high,low}_coverage_samples_{name}.txt` | `depth.snake:define_low_coverage_samples` |
| `ref_panel` | `output/ssets/highcov_notchimeric_samples_{name}.txt` | `reference_panel.smk:get_highcov_notchimeric_samples` |
| `unrelated_highcov`, `pca_downsampled` | `output/refpanel/{unrelated,downsampled}-samples_{name}.txt` | `reference_panel.smk` |
| `smc_cluster`, `smc_gone_pop` | `output/refpanel/smc/{cluster,pop}-*_samples_{name}.txt` | `reference_panel.smk` |
| `smc_lowroh` | `output/refpanel/smc/lowroh*-cluster-*_samples_{name}.txt` | `reference_panel.smk:set_for_smcpp_lowroh` |
| `smc_nosing` | `output/refpanel/smc/nosing*-cluster-*_samples_{name}.txt` | `reference_panel.smk:set_for_smcpp_nosing` |
| `dadi_pairs` | `output/refpanel/dadi/*--*_{name}_samples.txt` | `reference_panel.smk` |
| `moments_CIEA_NEPRC`, `moments_pop` | `output/moments/win-4000000/popfile/CIEA-NEPRC.pop` | `reference_panel.smk` |
| `angsd`, `angsd_pop` | `output/angsd_newest/bam/*_list.txt` | `angsd.smk` |
| `imputation_test` | `output/refpanel/imputation_test_samples.txt` | `glimpse.smk` |
| `glimpse_imputed` | `output/glimpse/imputed_samples_{name}.txt` | `glimpse.smk:get_imputed_samples` |
| `trio_samples`, `outgroup_highcov`, `chimeric_highcov` | `output/ssets/{trio,sister-species,chimeric_highcov}_samples_{name}.txt` | `analyses.smk` |
| `chimeric`, `samn_external` | `output/ssets/{chimeric,samn}_samples_{name}.txt` | `analyses.smk` |
| `panel_t2t`, `panel_joanna2` | `output/{mcc-refpanel-and-t2t,mcc-refpanel-and-joanna2}/vcfs/samples_*.tsv` | `reference_panel.smk` |
| `dnm_proband`, `dnm_parent` | `output/meta/dnm_good_trios.tsv` | `dnms_v2.ipynb` (manual) |
| `dnm_proband_ultima`, `dnm_parent_ultima` | `output/meta/dnm_good_trios_ultima.tsv` | `dnms_v2.ipynb` (manual) |
| `cohort`, `species`, `source`, `alt_id` | `data/meta/recoded_demo.tsv`, `data/meta/joanna_metadata.tsv` | `meta.snake` |

**Manual prerequisite:** the DNM columns come from the QC-passing trio lists, which are *not*
produced by `dnm.smk`. Run the **"Persist the QC-passing trios"** cell of the root-level
`dnms_v2.ipynb` first; it writes `output/meta/dnm_good_trios{,_ultima}.tsv` along with
`.provenance.txt` files recording the `METHOD` and `FILTRATION` that produced them. Rerun that
cell after changing either setting.

**Outputs:** `output/meta/sample_membership_table.tsv` (one row per individual, boolean flag or
label per analysis). The companion `output/meta/sample_sets_to_analyses.tsv` is a hand-maintained
reference mapping each sample set to the rule that defines it and the analyses that consume it;
no script reads or writes it.

```bash
python scripts/build_sample_membership_table.py
```

**Caveats:**

- Missing input files are treated as empty sets rather than errors, so running against a
  partially built `output/` silently yields false negatives. Only `recoded_demo.tsv`,
  `joanna_metadata.tsv` and `dnm_good_trios.tsv` fail loudly.
- `glimpse_imputed` counts every sample GLIMPSE imputed (555), which is **not** the same as the
  `low_coverage` column (97). `depth.snake` defines low coverage from mosdepth, whereas
  `glimpse.smk` imputes everything that is not high-coverage, plus the three downsampled
  `imputation_test` individuals. All 97 mosdepth low-coverage samples are among the 555.

Two companion scripts generate focused tables for subsets of the dataset:

- `python scripts/build_lowcov_sample_table.py` → `output/meta/lowcov_samples_table.{tsv,md}` (low-coverage NEX/Brazil metadata, mean depths, and analysis membership)
- `python scripts/build_samn_sample_table.py` → `output/meta/samn_samples_table.{tsv,md}` (the 5 public NCBI BioSample `SAMN` WGS samples: SRA accessions, species, depth, trio role, and panel membership)

---

## 11. Admixture history modeling

The `admix_modeling/` git submodule (`nspope/marmoset-introgression`) runs a standalone linkage-disequilibrium demographic analysis modeling the founding of the CIEA and NEPRC captive colonies from wild *Callithrix* populations.

**Key steps:**

- **Model fitting & introgression testing** — fits an admixture graph (two-locus LD statistics via `moments.LD`) to wild-panel genotype likelihoods and colony genotype calls, testing whether *C. penicillata* contributed to either colony's founding via profile likelihoods and likelihood-ratio tests (`pixi run workflow`)
- **Simulation validation** — simulates the fitted demographic model under `msprime` and compares observed LD statistics against `moments.LD` expectations (`pixi run validation`)

**Outputs:** `admix_modeling/results/dstats/` (including paper figures, tables, fitted model files, and typeset supplement under `results/dstats/paper/`) and `admix_modeling/results/validation-genome/`.

```bash
cd admix_modeling
pixi install
pixi run workflow
pixi run validation
```

See [admix_modeling/README.md](admix_modeling/README.md) for input configuration, runtime, and GPU requirements.

---

## Scripts

Helper scripts used by the Snakemake workflows, located in `scripts/`.

### Python

| Script | Description |
|--------|-------------|
| `add_ancestral_states.py` | Annotates a VCF with ancestral allele (AA) states from an ancestral FASTA |
| `annotate_with_ab.py` | Computes allele balance (Phred-scaled beta-binomial p-value) and flags extreme AB sites |
| `build_lowcov_sample_table.py` | Builds the low-coverage NEX/Brazil sample summary table (`output/meta/lowcov_samples_table.{tsv,md}`) |
| `build_samn_sample_table.py` | Builds the summary table for the 5 public SAMN samples (`output/meta/samn_samples_table.{tsv,md}`) |
| `build_sample_membership_table.py` | Collates all per-analysis sample lists into `output/meta/sample_membership_table.tsv` (run last; see [Sample membership table](#10-sample-membership-table)) |
| `count_alleles_by_annotation.py` | Counts per-sample alleles stratified by SIFT annotation (parallel with Ray) |
| `discard_snp_clusters.py` | Removes clustered SNPs within a configurable distance (default 10 bp) |
| `get_vaf_metrics.py` | Computes per-sample VAF distributions at het sites, binned in 0.1 increments |
| `invert_lifted_bed.py` | Inverts `halLiftover` BED files onto reference coordinates and infers ancestral contig strand orientation |
| `phase_my_denovos.py` | Phases de novo SNVs by read-backed phasing to determine parent-of-origin |
| `plink2treemix.py` | Converts PLINK `.frq.strat` files to TreeMix input format |
| `plot_glimpse_concordance.py` | Plots imputation concordance (r² vs. MAF) from GLIMPSE output (supports multiple inputs and `--combine` stacked panels) |
| `plot_mosdepth.py` | Creates interactive HTML coverage distribution plots from mosdepth output |
| `pooha.py` | Parent-of-origin haplotype annotator for trio VCFs |
| `process_beagle.py` | Manipulates BEAGLE genotype likelihood files (rename, subset, thin, concatenate) |
| `swap_ref_alt.py` | Swaps REF/ALT alleles and flips genotypes at specified positions |
| `vcf_to_sweepfinder.py` | Converts VCF to SweepFinder2 frequency input format |
| `windowed_heterozygosity.py` | Computes per-sample windowed heterozygosity (parallel with Ray) |
| `workflow_support.py` | Utility module: metadata lookups, ADMIXTURE CV parsing, callable-region bin filtering |

### R

| Script | Description |
|--------|-------------|
| `estAvgError.R` | ANGSD ABBA-BABA (`-doAbbababa2`) error estimation and D-statistics summary script |
| `fetch_mcc_demography.R` | Pulls dated MCC colony demographics, full weight histories, and departures from LabKey with row-count checks |
| `fetch_mcc_tables.R` | Fetches colony demographics and genomics data from MCC LabKey server |
| `fetch_prime_tables.R` | Fetches sequencing data (subjects, gVCFs, alignments) from PRIME-seq LabKey server |
| `plotting_funcs.R` | TreeMix tree plotting functions (coordinate computation and rendering) |

### AWK

| Script | Description |
|--------|-------------|
| `bedwtrack_to_table.awk` | Parses BED files with track headers, appends sample ID column |
| `gvcf_to_bed.awk` | Converts GVCF records to callable BED intervals |
| `identify_polarizable.awk` | Classifies SNPs as polarizable/unpolarizable based on outgroup concordance |
| `maplen.awk` | Computes total genetic map length and chromosome count from recombination maps |
| `mean_gq_per_sample.awk` | Computes mean GQ per sample from a tabular GQ file |
| `mean_var_gq.awk` | Computes mean and standard deviation of GQ per sample |
| `reorder_samples_seg.awk` | Reorders sample ID pairs to consistent lexicographic order |

### Bash

| Script | Description |
|--------|-------------|
| `split_genome.sh` | Splits a genome into chunk BED files from a FASTA index (configurable chunk size, skips chroms < 5 Mb) |

---

## Jupyter notebooks

Key notebooks in `scripts/` for downstream analysis and figure generation:

| Notebook | Description |
|----------|-------------|
| `collate_metadata.ipynb` | Merges and cleans metadata tables |
| `variants_qc.ipynb` | Variant QC analysis and plots |
| `check_sample_sex.ipynb` | Verifies sample sex from genomic data |
| `compare_ibis_ped.ipynb` | Compares IBIS-inferred vs. recorded pedigrees |
| `find_imputation_test_individuals.ipynb` | Selects individuals for imputation concordance testing |
| `diversity_stats_from_zarr.ipynb` | Computes diversity statistics (π, dxy) from Zarr arrays |
| `plot_plink_pca.ipynb` | Plots PCA results |
| `plot_admixture.ipynb` | Plots ADMIXTURE bar charts |
| `plot_fst_mat.ipynb` | Plots FST matrices |
| `plot_garlic_roh.ipynb` | Plots GARLIC ROH results |
| `plot_heterozygosity.ipynb` | Plots per-sample and windowed heterozygosity |
| `plot_smc.ipynb` | Plots SMC++ demographic history |
| `plot_gone.ipynb` | Plots GONE effective population size estimates |
| `plot_dadi_model.ipynb` | Plots dadi demographic models and SFS fits |
| `plot_pyrho.ipynb` | Plots pyrho recombination rate estimates |
| `compare_pyrho_crossovers.ipynb` | Compares pyrho estimates with crossover data |
| `plot_sift.ipynb` | Plots SIFT functional annotation results, including masked vs. recessive and additive realized genetic load across colonies |
| `compare_plof_phenotypes.ipynb` | Tests rare `strict_plof` carriers (NDD, ClinGen HI 3, and OMIM recessive homozygotes) vs. non-carriers for adult weight, mating outcomes, and Cox survival |
| `marm_vs_human_rvis.ipynb` | Compares marmoset vs. human genic RVIS scores (Spearman correlation, decile boxplots, and most discordant genes) |
| `plot_enrichments.ipynb` | Plots functional enrichment results for sweep regions |
| `plot_pedigrees.ipynb` | Plots pedigree structures |
| `plot_map.ipynb` | Plots genetic/recombination maps |
| `plot_mcc_maps.ipynb` | Plots MCC colony geographic maps |
| `angsd_admix_fst.ipynb` | ANGSD-based admixture and FST analysis |
| `plot_angsd_fst.ipynb` | Plots ANGSD FST results |

The root-level `dnms.ipynb` notebook computes de novo mutation rates and generates figures from the `dnm.smk` output.

---

## Output directory structure

| Directory | Contents |
|-----------|----------|
| `data/ref/` | Reference genome (calJac4), mappability masks, CpG annotations, GTF |
| `data/meta/` | Sample metadata, pedigree tables, BAM/CRAM path mappings |
| `output/processing/` | Filtered VCFs, INFO quantiles, VAF metrics, per-sample QC stats |
| `output/mosdepth/` | Per-sample depth of coverage statistics and plots |
| `output/callable/` | Per-sample and consensus callable BED files |
| `output/eagle/` | Eagle-phased VCFs (reference panel) |
| `output/refpanel/` | Reference panel analyses: PCA, ADMIXTURE, IBIS, KING, SMC++, GONE, pyrho, dadi, SweepFinder2, SIFT4G, heterozygosity, FST, Zarr |
| `output/ancestral*/` | Ancestral allele annotations, polarizable site lists, SFS |
| `output/glimpse/` | GLIMPSE-imputed VCFs and concordance evaluation |
| `output/mergedpanel/` | Merged panel: VCFs, plink, IBIS, KING, PCA, FST, GARLIC ROH, diversity, bedGraphs, Zarr |
| `output/high_impact/` | High-impact variant genotypes, pLoF filter annotations, and cohort carrier summaries |
| `output/dnms/` | De novo mutation calls, phased DNMs, IGV reports, FNR estimates |
| `output/angsd_newest/` | ANGSD genotype likelihoods, fastmixture, NGSadmix, PCA, SAF, SFS, FST, ABBA-BABA D-statistics (`dstat/`) |
| `output/meta/` | Sample membership table, focused low-coverage/SAMN sample tables, and QC-passing DNM trio lists |
| `output/pedigrees/` | Plotted pedigree notebooks |
| `output/missing_mask/` | Missing-data masks for SMC++ |

---

> **Note:** This README was generated with the assistance of generative AI (GitHub Copilot) under human supervision and review. All analysis code, workflows, and scripts in this repository were written by humans.
