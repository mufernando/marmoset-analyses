import polars as pl
import sys
import os
import altair as alt
import zarr
import itertools
# Add scripts directory to path
sys.path.insert(1, './scripts')
from workflow_support import *

# Config
configfile: "config/mcc_838_fixed.yaml"

# Essential paths
out_path = config["output_path"]
path_metadata = f"{out_path}/meta/metadata.tsv"
path_full_metadata = "data/meta/recoded_demo.tsv"

fullmeta = pl.read_csv(path_full_metadata, separator="\t")
add = pl.DataFrame({"id": ["NEX1-10", "NEX1-13", "NEX1-14", "NEX1-15", "NEX1-16", "NEX1-19", "NEX1-20", "Baguette", "Maisie"], "recoded_source": ["Cpenicillata-DF", "Cjacchus-NE", "Cjacchus-NE", "Cjacchus-NE", "Cjacchus-NE", "Cjacchus-SE", "Cjacchus-SE", "priT2T", "secT2T"]})
add = add.with_columns(colony=pl.col("recoded_source"))
meta = pl.concat([fullmeta, add], how="diagonal")
if not os.path.exists(path_metadata):
    os.makedirs(os.path.dirname(path_metadata), exist_ok=True)
    meta.write_csv(path_metadata, separator="\t")


path_to_chrom_sizes = "data/ref/calJac4.chrom.sizes"

# Read and filter chromosome data
chrom_sizes = pl.read_csv(path_to_chrom_sizes, separator="\t", has_header=False)
chrom_sizes = chrom_sizes.rename({"column_1": "chromosome", "column_2": "size"})
chrom_sizes = chrom_sizes.filter(
    ~(
        pl.col("chromosome").str.contains("Un") |
        pl.col("chromosome").str.contains("M") |
        pl.col("chromosome").str.contains("random") 
    )
)
#selected_chroms = ["chr1", "chr2", "chr5", "chr10", "chr20"]
autosomal_chroms = chrom_sizes.filter(~(pl.col("chromosome").str.contains("X") | pl.col("chromosome").str.contains("Y")))["chromosome"].to_list()
#all_chroms = chrom_sizes["chromosome"].to_list()


# PCA output files
pca_out = [f"{out_path}/pca/high-cov_{config['name']}.eigenval", f"{out_path}/pca/low-cov_{config['name']}.sscore"]


admixture_out = [f"{out_path}/admixture/CV_high-cov_{config['name']}.pdf"]

out_fst = [ f"{out_path}/fst/all_{config['name']}.fst.summary"]

rule all:
    input: 
        pca_out,
        out_fst

## Splitting and adjusting the original VCF file

rule samples_from_vcf:
    input: config["vcf_path"]
    output: f"{out_path}/vcfs/samples_{config['name']}.tsv"
    run:
        shell(f"bcftools query -l {input[0]} > {output[0]}")

rule split_vcf_and_adjust:
    input: ancient(config["vcf_path"]), ancient(f"{config['vcf_path']}.tbi"), f"{out_path}/vcfs/samples_{config['name']}.tsv"
    output: f"{out_path}/vcfs/{{chrom}}_{config['name']}.vcf.gz"
    resources: threads=2
    params:
        hwe = 0.0 # this is not recommended as it can erase real population structure https://pmc.ncbi.nlm.nih.gov/articles/PMC9541430/#men13646-sec-0002
    run:
        tmp_rename_map = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'rename_map.txt')
        tmp_renamed_vcf = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'tmp_renamed_vcf.bcf')
        tmp1 = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'tmp1.bcf')
        tmp2 = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'tmp2.bcf')
        shell(f"sed 's/_/-/g' {input[2]} | paste {input[2]} - > {tmp_rename_map}")
        shell(f"bcftools reheader -s {tmp_rename_map} {input[0]} -o {tmp_renamed_vcf}")
        shell(f"mv {tmp_renamed_vcf} {tmp2}")
        shell(f"bcftools index {tmp2}")
        shell("bcftools view --min-ac=1 --types snps -m 2 -M 2 --threads {resources.threads} -Ob -r {wildcards.chrom} {tmp2} -o {tmp1}")
        shell("bcftools +setGT {tmp1} -Oz -o {output[0]} -- -t q -n . -i 'FORMAT/DP<2'")
        shell("bcftools index {output[0]}")
        shell("rm {tmp_rename_map} {tmp1} {tmp2}")


rule renamed_samples_from_vcf:
    input: config["vcf_path"]
    output: f"{out_path}/vcfs/renamed_samples_{config['name']}.tsv"
    run:
        shell(f"bcftools query -l {input[0]} | sed 's/_/-/g' > {output[0]}")

rule get_low_and_high_coverage_sets:
    input: f"{out_path}/vcfs/renamed_samples_{config['name']}.tsv", "output/mosdepth/high_coverage_samples_mcc-838-fixed.txt"
    output:
        low_coverage_samples = f"{out_path}/vcfs/low-cov-samples_{config['name']}.tsv",
        high_coverage_samples = f"{out_path}/vcfs/high-cov-samples_{config['name']}.tsv"
    run:
        df = pl.read_csv(input[0], separator="\t", has_header=False)
        high_cov_samples = pl.read_csv(input[1], separator="\t", has_header=False)["column_1"].to_list()
        df = df.with_columns(column_2 = pl.col("column_1"))
        high_cov = df.filter(pl.col("column_1").is_in(high_cov_samples))
        low_cov = df.filter(~pl.col("column_1").is_in(high_cov_samples))
        high_cov.write_csv(output.high_coverage_samples, separator="\t", include_header=False)
        low_cov.write_csv(output.low_coverage_samples, separator="\t", include_header=False)

# Analyses with the reference panel

rule vcf_to_plink:
    input: f"{out_path}/vcfs/{{chrom}}_{config['name']}.vcf.gz"
    output:
        bed=temp(f"{out_path}/plink/{{chrom}}_{config['name']}.bed"),
        fam=temp(f"{out_path}/plink/{{chrom}}_{config['name']}.fam"),
        bim=temp(f"{out_path}/plink/{{chrom}}_{config['name']}.bim")
    wildcard_constraints:
        chrom="chr[0-9]+"
    run:
        out = os.path.splitext(output["bed"])[0]
        shell("plink --threads 2 --memory 10000 --vcf {input[0]} --allow-extra-chr --set-missing-var-ids '@:#\$1,\$2' --make-bed --out {out}")

rule concat_chrom_plink:
    input:
        plink_beds=[f"{out_path}/plink/{chrom}_{config['name']}.bed" for chrom in autosomal_chroms],
        plink_fams=[f"{out_path}/plink/{chrom}_{config['name']}.fam" for chrom in autosomal_chroms],
        plink_bims=[f"{out_path}/plink/{chrom}_{config['name']}.bim" for chrom in autosomal_chroms],
        low_cov_samples=f"{out_path}/vcfs/low-cov-samples_{config['name']}.tsv",
        high_cov_samples=f"{out_path}/vcfs/high-cov-samples_{config['name']}.tsv"
    output:
        bed=temp(f"{out_path}/plink/all_{config['name']}.bed"),
        fam=temp(f"{out_path}/plink/all_{config['name']}.fam"),
        bim=temp(f"{out_path}/plink/all_{config['name']}.bim"),
        prune_in =temp(f"{out_path}/plink/all_{config['name']}.prune.in"),
        low_cov_bed=temp(f"{out_path}/plink/low-cov_{config['name']}.bed"),
        low_cov_fam=temp(f"{out_path}/plink/low-cov_{config['name']}.fam"),
        low_cov_bim=temp(f"{out_path}/plink/low-cov_{config['name']}.bim"),
        high_cov_bed=temp(f"{out_path}/plink/high-cov_{config['name']}.bed"),
        high_cov_fam=temp(f"{out_path}/plink/high-cov_{config['name']}.fam"),
        high_cov_bim=temp(f"{out_path}/plink/high-cov_{config['name']}.bim")
    run:
        tmp_filelist = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'filelist.txt')
        with open(tmp_filelist, 'w') as f:
            for bed in input.plink_beds:
                f.write(f"{bed.replace('.bed', '')}\n")
        plink_prefix_out = os.path.splitext(output["bed"])[0]
        high_cov_prefix_out = os.path.splitext(output["high_cov_bed"])[0]
        low_cov_prefix_out = os.path.splitext(output["low_cov_bed"])[0]
        shell(f"plink --threads 2 --memory 20000 --merge-list {tmp_filelist} --mac 3 --make-bed --out {plink_prefix_out}")
        shell(f"plink --threads 4 --memory 20000 --bfile {plink_prefix_out} --indep-pairwise 100 10 0.2 --out {plink_prefix_out}")
        shell(f"plink --threads 2 --memory 20000 --bfile {plink_prefix_out} --keep-fam {input.high_cov_samples} --make-bed --out {high_cov_prefix_out}")
        shell(f"plink --threads 2 --memory 20000 --bfile {plink_prefix_out} --keep-fam {input.low_cov_samples} --make-bed --out {low_cov_prefix_out}")

rule run_pca:
    input:
        bed=f"{out_path}/plink/high-cov_{config['name']}.bed",
        fam=f"{out_path}/plink/high-cov_{config['name']}.fam",
        bim=f"{out_path}/plink/high-cov_{config['name']}.bim",
        prune_in = f"{out_path}/plink/all_{config['name']}.prune.in"
    output:
        eigenval=f"{out_path}/pca/high-cov_{config['name']}.eigenval",
        acount=f"{out_path}/pca/high-cov_{config['name']}.acount"
    params:
        mac=7,
        hwe=0.00001,
        num_pcs=30
    run:
        input_root = os.path.splitext(input["bed"])[0]
        pruned_root = f"{input_root}_pruned"
        out_root = os.path.splitext(output["eigenval"])[0]
        shell(f"plink --threads 2 --memory 10000 --bfile {input_root} --extract {input.prune_in} --make-bed --out {pruned_root}")
        shell(f"plink2 --threads 2 --memory 10000 --bfile {pruned_root} --mac {params.mac} --hwe {params.hwe} --pca allele-wts {params.num_pcs} vcols=chrom,ref,alt  --freq counts --out {out_root}")

rule project_low_cov_pca:
    input:
        bed=f"{out_path}/plink/low-cov_{config['name']}.bed",
        fam=f"{out_path}/plink/low-cov_{config['name']}.fam",
        bim=f"{out_path}/plink/low-cov_{config['name']}.bim",
        high_cov_pca = f"{out_path}/pca/high-cov_{config['name']}.eigenval",
        prune_in = f"{out_path}/plink/all_{config['name']}.prune.in"
    output:
        pca = f"{out_path}/pca/low-cov_{config['name']}.sscore"
    params:
        num_pcs=30
    run:
        high_cov_freq = input.high_cov_pca.replace(".eigenval", ".acount")
        egeinvec_allele = input.high_cov_pca.replace(".eigenval", ".eigenvec.allele")
        in_root = input.bed.replace(".bed","")
        out_root = output.pca.replace(".sscore", "")
        shell(f"plink2 --threads 2 --memory 10000 --bfile {in_root} --read-freq {high_cov_freq} --score {egeinvec_allele} 2 5 header-read no-mean-imputation variance-standardize --score-col-nums 6-{6+params.num_pcs-1} --out {out_root}")

rule plot_pca:
    input:
        pca = f"{out_path}/pca/all_{config['name']}.eigenval",
    output:
        plotted_ipynb = f"{out_path}/pca/all_{config['name']}.ipynb"
    run:
        shell(f"papermill scripts/plot_plink_pca.ipynb {output['plotted_ipynb']} -p path_meta {path_metadata} -p path_eigenval {input[0]} -p not_run_umap True")

## ADMIXTURE

rule get_pruned_plink:
    input: bed = f"{out_path}/plink/high-cov_{config['name']}.bed",
        prune_in = f"{out_path}/plink/all_{config['name']}.prune.in"
    output: f"{out_path}/admixture/high-cov_{config['name']}.bed"
    run:
        shell(f"plink --threads 4 --memory 20000 --bfile {input_root} --extract {input.prune_in} --make-bed --out {pruned_root}")
        shell(f"plink --threads 4 --memory 20000 --bfile {pruned_root} --make-bed --out {out_root}")

rule cross_validation_admixture:
    input:
        bed= f"{out_path}/admixture/all_{config['name']}.bed"
    output:
        cv_output = f"{out_path}/admixture/all_{config['name']}_{{K}}.out",
        P_output = f"{out_path}/admixture/all_{config['name']}.{{K}}.P",
        Q_output = f"{out_path}/admixture/all_{config['name']}.{{K}}.Q"
    run:
        PQ_prefix=f"all_{config['name']}"
        shell(f"admixture --cv {input.bed} {wildcards.K} | tee {output.cv_output}")
        shell(f"mv {PQ_prefix}.{wildcards.K}.P {output.P_output}")
        shell(f"mv {PQ_prefix}.{wildcards.K}.Q {output.Q_output}")

rule merge_and_plot_cv:
    input:
        [f"{out_path}/admixture/all_{config['name']}_{K}.out" for K in range(1,10)]
    output:
        tsv=f"{out_path}/admixture/CV_all_{config['name']}.tsv",
        pdf=f"{out_path}/admixture/CV_all_{config['name']}.pdf"
    run:
        shell(f"rm -f tmp_cv_filtered_{config['name']}.out")
        for f in input:
            shell(f"grep -h CV {f} >> tmp_cv_filtered_{config['name']}.out")
        k,cv = read_admixture_cv(f"tmp_cv_filtered_{config['name']}.out")
        df = pl.DataFrame({"K": k, "CV": cv})
        chart = alt.Chart(df).mark_line(point=True).encode(
            x=alt.X('K:O', title='Number of Clusters (K)'),
            y=alt.Y('CV:Q', title='Cross-Validation Error'),
            tooltip=['K', 'CV']
        )
        # Save the plot
        df.write_csv(output.tsv)
        chart.save(output.pdf)


## FST

rule get_fst_clusters:
    input:
        all_samples = f"{out_path}/vcfs/renamed_samples_{config['name']}.tsv",
        demo = path_metadata,
    output:
        clusters = f"{out_path}/fst/all_{config['name']}.clusters", samples_file = f"{out_path}/fst/all_{config['name']}.samples"
    run:
        vcf_samples = pl.read_csv(input.all_samples, separator="\t", has_header=False)["column_1"].to_list()
        demo = pl.read_csv(input.demo, separator="\t")
        demo = demo.filter(pl.col("id").is_in(vcf_samples))
        out_df = demo.with_columns(
            pl.col("id").alias("FID"),
            pl.col("id").alias("IID"),
            pl.col("recoded_source").alias("pop")
        ).select(["FID", "IID", "pop"])
        print(out_df)
        out_df.write_csv(output[0], separator="\t", include_header=False)
        out_df.select(["IID"]).write_csv(output[1], separator="\t", include_header=False)

rule run_fst:
    input:
        bed=f"{out_path}/plink/all_{config['name']}.bed",
        fam=f"{out_path}/plink/all_{config['name']}.fam",
        bim=f"{out_path}/plink/all_{config['name']}.bim",
        clusters=f"{out_path}/fst/all_{config['name']}.clusters",
        samples_file = f"{out_path}/fst/all_{config['name']}.samples"
    output:
        f"{out_path}/fst/all_{config['name']}.fst.summary"
    run:
        bed_root = os.path.splitext(input.bed)[0]
        out_root = os.path.splitext(os.path.splitext(output[0])[0])[0]
        shell(f"plink2 --threads 2 --memory 10000 --keep-fam {input.samples_file} --mac 5 --bfile {bed_root} --within {input.clusters} --fst CATPHENO method=hudson --out {out_root}")
