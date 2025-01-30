import polars as pl
import sys
import os
import altair as alt
# Add scripts directory to path
sys.path.insert(1, './scripts')
from workflow_support import *

# Config
configfile: "config/mcc_838_fixed.yaml"

# Essential paths
out_path = "output"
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

# Define Eagle output files
eagle_out = [f"{out_path}/eagle/{chrom}_{config['name']}_highcov-notchimeric.phased.vcf.gz" for chrom in autosomal_chroms]

# SNPs in ref panel
snps_in_ref_panel = [f"{out_path}/refpanel/{chrom}_{config['name']}_snps_in_ref_panel.bed" for chrom in autosomal_chroms]

# IBIS output files
ibis_out = [f"{out_path}/refpanel/ibis/kinship_coefficients_{config['name']}.coef"]
unrelated_out = [f"{out_path}/refpanel/unrelated-samples_{config['name']}.txt"]

# PCA output files
pca_out = [f"{out_path}/refpanel/pca/{sset}_{config['name']}.eigenval" for sset in ["all", "unrelated"]]
pca_plots_out = [f"{out_path}/refpanel/pca/{sset}_{config['name']}.ipynb" for sset in ["all", "unrelated"]]

#admixture_out = [f"{out_path}/refpanel/admixture/CV_{sset}_{config['name']}.pdf" for sset in ["all", "unrelated"]]

smc_out = [f"{out_path}/refpanel/smc/unrelated_{config['name']}/model.final.pdf"]

pyrho_out = [f"{out_path}/refpanel/pyrho/{chrom}/{config['name']}_optimized.txt" for chrom in autosomal_chroms]


rule all:
    input: ibis_out, unrelated_out, snps_in_ref_panel, pca_out, pca_plots_out, smc_out, pyrho_out#, eagle_out

## Splitting and adjusting the original VCF file

rule split_vcf_and_adjust:
    input: ancient(config["processed_filtered_vcf_path"]), ancient(f"{config['processed_filtered_vcf_path']}.csi")
    output: f"{out_path}/vcfs/{{chrom}}_{config['name']}.unfiltered.vcf.gz"
    resources: threads=6
    params:
        hwe = 0.0 # this is not recommended as it can erase real population structure https://pmc.ncbi.nlm.nih.gov/articles/PMC9541430/#men13646-sec-0002
    run:
        tmp1 = tmp_vcf = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'tmp1.bcf')
        tmp2 = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'tmp2.bcf')
        tmp3 = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'tmp3.vcf')
        tmp4 = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'tmp4.vcf')
        shell("bcftools view --min-ac=1 --types snps -m 2 -M 4 --threads {resources.threads} -Ob -r {wildcards.chrom} {input[0]} -o {tmp1}")
        shell("bcftools +setGT {tmp1} -Ob -o {tmp2} -- -t q -n . -i 'FORMAT/DP=0'")
        shell("bcftools +fill-tags {tmp2} -Ov -o {tmp3} -- -t all")
        # Converting . genotypes to ./.; this is stupid but I think setGT is not doing the right thing with the ploidy of missing genos; tried using a custom GT but didn't work
        shell("sed -E 's/\\t\\.:/\\t\\.\\/\\.:/g' {tmp3} > {tmp4}")
        shell("bcftools view {tmp4} --threads {resources.threads} -i 'INFO/HWE>={params.hwe}' -Oz -o {output[0]}")
        shell("bcftools index {output[0]}")
        shell("rm {tmp1} {tmp2} {tmp3} {tmp4}")


## Getting samples from the VCF file
rule samples_from_vcf:
    input: f"{out_path}/vcfs/chr20_{config['name']}.vcf.gz"
    output: f"{out_path}/vcfs/samples_{config['name']}.tsv"
    run:
        shell(f"bcftools query -l {input} > {output}")

## Getting high-cov not-chimeric samples
rule get_highcov_notchimeric_samples:
    input: f"{out_path}/mosdepth/high_coverage_samples_{config['name']}.txt", vcf_samples = f"{out_path}/vcfs/samples_{config['name']}.tsv"
    output: f"{out_path}/ssets/highcov_notchimeric_samples_{config['name']}.txt"
    run:
        highcov_samples = set(pl.read_csv(input[0], separator="\t", has_header=False)["column_1"].to_list())
        vcf_samples = set(pl.read_csv(input[1], separator="\t", has_header=False)["column_1"].to_list())
        demo = pl.read_csv("data/meta/recoded_demo.tsv", separator="\t")
        notchimeric_samples = set(demo.filter(~pl.col("recoded_source").is_in(["CLEA","CAS","calJac","calKuh","calGeo"]))["id"].to_list())
        highcov_notchimeric_samples = highcov_samples.intersection(notchimeric_samples)
        highcov_notchimeric_invcf_samples = highcov_notchimeric_samples.intersection(vcf_samples)
        print(f"Number of high cov samples: {len(highcov_samples)}")
        print(f"Number of notchimeric samples: {len(notchimeric_samples)}")
        print(f"Number of vcf samples: {len(vcf_samples)}")
        print(f"Number of high cov notchimeric samples: {len(highcov_notchimeric_samples)}")
        print(f"Number of high cov notchimeric samples in vcf: {len(highcov_notchimeric_invcf_samples)}")
        # Create a DataFrame and use its write_csv method
        df = pl.DataFrame({"column_1": list(highcov_notchimeric_invcf_samples)})
        df.write_csv(output[0], separator="\t", include_header=False)


## Subsetting the VCF file to only keep high-cov not-chimeric samples
rule subset_vcf:
    input: vcf = f"{out_path}/vcfs/{{chrom}}_{config['name']}.unfiltered.vcf.gz", samples = f"{out_path}/ssets/highcov_notchimeric_samples_{config['name']}.txt"
    output: f"{out_path}/vcfs/{{chrom}}_{config['name']}_highcov-notchimeric.bcf", f"{out_path}/vcfs/{{chrom}}_{config['name']}_highcov-notchimeric.bcf.csi"
    run:
        samples_path = input["samples"]
        shell("bcftools view -S {samples_path} {input.vcf} -Ob -o {output[0]}.tmp")
        shell("bcftools +fill-tags {output[0]}.tmp -Ob -o {output[0]}.tmp2 -- -t all")
        shell("bcftools view -i 'MAC>=1' -m 2 -M 2 {output[0]}.tmp2 -Ob -o {output[0]}") # Just keeping variant sites after subsampling
        shell("rm {output[0]}.tmp {output[0]}.tmp2")
        shell("bcftools index {output[0]}")

"""
rule get_eagle_map:
    input: f"{out_path}/pyrho/{{chrom}}_unrelated-highcov_{config['name']}/optimized.txt"
    output: f"{out_path}/eagle/genetic_map_{{chrom}}_{config['name']}.txt.gz"
    run:
        out_without_gz = output[0].replace(".gz", "")
        chrom = wildcards.chrom
        pyrho_map = pl.read_csv(input[0], separator="\t", new_columns=["start", "end", "r"])
        chrom_sizes = pl.read_csv("data/ref/calJac4.chrom.sizes", separator="\t", new_columns=["chromosome", "length"])
        chrom_len = chrom_sizes.filter(pl.col("chromosome")==chrom)["length"].item()
        if pyrho_map[-1,]["end"].item() != chrom_len:
            new_row = pl.DataFrame({"start": [pyrho_map[-1,]["end"].item()], "end": [chrom_len], "r": [0.0]})
            print(new_row)
            pyrho_map = pl.concat([pyrho_map, new_row], how="vertical")
        pyrho_map.tail()
        if pyrho_map[0,]["start"].item() != 0:
            new_row = pl.DataFrame({"start": [0], "end": [pyrho_map[0,]["start"].item()], "r": [0.0]})
            print(new_row)
            pyrho_map = pl.concat([new_row, pyrho_map], how="vertical")

        pyrho_map.head()
        #pyrho_map = pyrho_map.with_columns(pl.lit(1e-8).alias("r"))
        pyrho_map = pyrho_map.with_columns((pl.col("r")*1_000_000*100).alias("cM/Mb")).with_columns((100*pl.col("r")*(pl.col("end")-pl.col("start"))).alias("cM")).with_columns(pl.col("cM").cum_sum().alias("cM"))
        eagle_map = pyrho_map.select("end", "cM/Mb", "cM")
        eagle_map = eagle_map.with_columns(pl.lit(chrom).alias("chr")).select("chr", "end", "cM/Mb", "cM").rename({"end": "position", "cM/Mb": "COMBINED_rate(cM/Mb)", "cM": "Genetic_Map(cM)"})
        eagle_map.write_csv(out_without_gz, separator="\t")
        shell("gzip {out_without_gz}")
"""

rule run_eagle:
    input:
        #genetic_map = f"{out_path}/eagle/genetic_map_{{chrom}}_{config['name']}.txt.gz",
        genetic_map = f"data/meta/genetic_map_1cMperMb.txt",
        vcf = f"{out_path}/vcfs/{{chrom}}_{config['name']}_highcov-notchimeric.bcf"
    output:
        f"{out_path}/eagle/{{chrom}}_{config['name']}_highcov-notchimeric.phased.vcf.gz"
    resources: threads=6
    run:
        out_prefix = output[0].replace(".vcf.gz", "")
        shell("eagle --vcf {input.vcf} --vcfOutFormat z --outPrefix {out_prefix} --geneticMapFile {input.genetic_map} --numThreads {resources.threads}")

#
rule get_snps_in_ref_panel:
    input: f"{out_path}/eagle/{{chrom}}_{config['name']}_highcov-notchimeric.phased.vcf.gz"
    output: f"{out_path}/refpanel/{{chrom}}_{config['name']}_snps_in_ref_panel.bed"
    run:
        shell(f"bcftools query -f '%CHROM\t%POS0\t%POS\n' {input} > {output}")

# Analyses with the reference panel

rule vcf_to_plink:
    input: f"{out_path}/eagle/{{chrom}}_{config['name']}_highcov-notchimeric.phased.vcf.gz"
    output:
        bed=temp(f"{out_path}/refpanel/plink/{{chrom}}_{config['name']}.bed"),
        fam=temp(f"{out_path}/refpanel/plink/{{chrom}}_{config['name']}.fam"),
        bim=temp(f"{out_path}/refpanel/plink/{{chrom}}_{config['name']}.bim")
    wildcard_constraints:
        chrom="chr[0-9]+"
    run:
        out = os.path.splitext(output["bed"])[0]
        shell("plink --threads 2 --memory 10000 --vcf {input[0]} --allow-extra-chr --set-missing-var-ids '@:#\$1,\$2' --make-bed --out {out}")

rule concat_chrom_plink:
    input:
        plink_beds=[f"{out_path}/refpanel/plink/{chrom}_{config['name']}.bed" for chrom in autosomal_chroms],
        plink_fams=[f"{out_path}/refpanel/plink/{chrom}_{config['name']}.fam" for chrom in autosomal_chroms],
        plink_bims=[f"{out_path}/refpanel/plink/{chrom}_{config['name']}.bim" for chrom in autosomal_chroms]
    output:
        bed=temp(f"{out_path}/refpanel/plink/all_{config['name']}.bed"),
        fam=temp(f"{out_path}/refpanel/plink/all_{config['name']}.fam"),
        bim=temp(f"{out_path}/refpanel/plink/all_{config['name']}.bim")
    run:
        tmp_filelist = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'filelist.txt')
        with open(tmp_filelist, 'w') as f:
            for bed in input.plink_beds:
                f.write(f"{bed.replace('.bed', '')}\n")
        plink_prefix_out = os.path.splitext(output["bed"])[0]
        shell(f"plink --threads 2 --memory 20000 --merge-list {tmp_filelist} --make-bed --out {plink_prefix_out}")

rule ibis:
    input:
        bed=f"{out_path}/refpanel/plink/{{chrom}}_{config['name']}.bed",
        fam=f"{out_path}/refpanel/plink/{{chrom}}_{config['name']}.fam",
        bim=f"{out_path}/refpanel/plink/{{chrom}}_{config['name']}.bim"
    output:
        ibd = f"{out_path}/refpanel/ibis/{{chrom}}_{config['name']}.seg"
    resources: threads=4
    params:
        maf=0.05, hwe=0.01
    run:
        input_root = os.path.splitext(input["bed"])[0]
        out = os.path.splitext(output["ibd"])[0]
        tmp_bfile = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'temp')
        shell("plink --bfile {input_root} --maf {params.maf} --hwe {params.hwe} --make-bed --out {tmp_bfile}")
        shell("ibis {tmp_bfile}.bed {tmp_bfile}.bim {tmp_bfile}.fam -t {resources.threads} -ibd2 -mL2 3 -hbd -printCoef -f {out}")

rule ibis_coef:
    input:
        bed=expand(f"{out_path}/refpanel/plink/{{chrom}}_{config['name']}.bed", chrom=autosomal_chroms),
        fam=expand(f"{out_path}/refpanel/plink/{{chrom}}_{config['name']}.fam", chrom=autosomal_chroms),
        bim=expand(f"{out_path}/refpanel/plink/{{chrom}}_{config['name']}.bim", chrom=autosomal_chroms),
        ibd=expand(f"{out_path}/refpanel/ibis/{{chrom}}_{config['name']}.seg", chrom=autosomal_chroms)
    output:
        maplen = f"{out_path}/refpanel/ibis/{config['name']}.maplen.tsv",
        coef = f"{out_path}/refpanel/ibis/kinship_coefficients_{config['name']}.coef"
    run:
        # compute total length from chrom_sizes
        shell("./scripts/maplen.awk {input.bim} > {output.maplen}")
        # grab the Total length from the output maplen
        total_len = pl.read_csv(output.maplen, has_header=True, separator="\t")["Total_length"].item()
        print(f"Total length: {total_len}")
        shell("seg2coef {total_len} {input.fam[0]} {input.ibd} > {output.coef}")

rule get_unrelated_set:
    input: ibis_coef = f"{out_path}/refpanel/ibis/kinship_coefficients_{config['name']}.coef"
    output: f"{out_path}/refpanel/unrelated-samples_{config['name']}.txt"
    params:
        kinship_threshold = 0.0625
    run:
        ftemp = tempfile.NamedTemporaryFile()
        shell("papermill scripts/find_unrelated_set.ipynb {ftemp.name} -p path_ibis_input {input[0]} -p path_independent_out {output[0]} -p kinship_threshold {params.kinship_threshold}")

def get_sset_fname(wildcards):
    if wildcards.sset == "all":
        return f"{out_path}/ssets/highcov_notchimeric_samples_{config['name']}.txt"
    elif wildcards.sset == "unrelated":
        return f"{out_path}/refpanel/unrelated-samples_{config['name']}.txt"

rule run_pca:
    input:
        bed=f"{out_path}/refpanel/plink/all_{config['name']}.bed",
        fam=f"{out_path}/refpanel/plink/all_{config['name']}.fam",
        bim=f"{out_path}/refpanel/plink/all_{config['name']}.bim",
        sample_set = get_sset_fname
    output:
        eigenval=f"{out_path}/refpanel/pca/{{sset}}_{config['name']}.eigenval"
    params:
        mac=2,
        hwe=0.0000001,
        num_pcs=30
    run:
        input_root = os.path.splitext(input["bed"])[0]
        pruned_root = f"{input_root}_pruned"
        out_root = os.path.splitext(output["eigenval"])[0]
        shell(f"plink --threads 2 --memory 10000 --bfile {input_root} --indep-pairwise 100 10 0.2 --out {out_root}")
        shell(f"plink --threads 2 --memory 10000 --bfile {input_root} --extract {out_root}.prune.in --make-bed --out {pruned_root}")
        shell(f"plink --memory 10000 --bfile {pruned_root} --keep-fam {input.sample_set} --mac {params.mac} --hwe {params.hwe} --pca {params.num_pcs} --out {out_root}")

rule plot_pca:
    input:
        pca = f"{out_path}/refpanel/pca/{{sset}}_{config['name']}.eigenval",
    output:
        plotted_ipynb = f"{out_path}/refpanel/pca/{{sset}}_{config['name']}.ipynb"
    run:
        shell(f"papermill scripts/plot_plink_pca.ipynb {output['plotted_ipynb']} -p path_meta data/meta/recoded_demo.tsv -p path_eigenval {input[0]}")


## HAPLONET

rule get_unrelated_bcf:
    input: input_vcf=f"{out_path}/eagle/{{chrom}}_{config['name']}_highcov-notchimeric.phased.vcf.gz", unrelated_samples=f"{out_path}/refpanel/unrelated-samples_{config['name']}.txt"
    output: temp(f"{out_path}/refpanel/bcfs/{{chrom}}_{config['name']}_highcov-notchimeric.phased.unrelated.bcf")
    run:
        shell(f"bcftools view -S {input.unrelated_samples} {input.input_vcf} -Ob -o {output}")

rule haplonet_train:
    input:
        bcf = f"{out_path}/refpanel/bcfs/{{chrom}}_{config['name']}_highcov-notchimeric.phased.unrelated.bcf"
    output:
        f"{out_path}/refpanel/haplonet/{{chrom}}_{config['name']}.loglike.npy"
    resources: threads=4
    run:
        out_root = output[0].replace(".loglike.npy", "")
        shell("haplonet train --vcf {input.bcf} --out {out_root} --threads {resources.threads}")

rule haplonet_pca:
    input: expand(f"{out_path}/refpanel/haplonet/{{chrom}}_{config['name']}.loglike.npy", chrom=autosomal_chroms)
    output: f"{out_path}/refpanel/haplonet/pca_{config['name']}.eigenvecs"
    resources: threads=6
    run:
        out_root = output[0].replace(".eigenvecs", "")
        tmp_filelist = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'haplonet.filelist')
        with open(tmp_filelist, 'w') as f:
            for fname in input:
                f.write(f"{fname}\n")
        shell(f"haplonet pca --filelist {tmp_filelist} --threads {resources.threads} --out {out_root}")


rule haplonet_admix:
    input: expand(f"{out_path}/refpanel/haplonet/{{chrom}}_{config['name']}.loglike.npy", chrom=autosomal_chroms)
    output: f"{out_path}/refpanel/haplonet/admix_{config['name']}.k{{k}}.q"
    resources: threads=6
    run:
        k = wildcards.k
        out_root = output[0].replace(".eigenvecs", "")
        tmp_filelist = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'haplonet.filelist')
        with open(tmp_filelist, 'w') as f:
            for fname in input:
                f.write(f"{fname}\n")
        shell(f"haplonet admix --filelist {tmp_filelist} --K {k} --threads {resources.threads} --seed 123 --out {out_root}")


## SMC stuff


rule index_for_vcf2smc:
    input: f"{out_path}/eagle/{{chrom}}_{config['name']}_highcov-notchimeric.phased.vcf.gz"
    output: f"{out_path}/eagle/{{chrom}}_{config['name']}_highcov-notchimeric.phased.vcf.gz.tbi"
    run:
        shell("tabix -p vcf {input}")

rule missing_mask:
    input: f"output/callable/gvcf/high-cov_5.callable.bed", f"data/ref/chroms.bed"
    output: f"{out_path}/missing_mask/{{chrom}}_{config['name']}.missing_mask.bed.gz", f"{out_path}/missing_mask/{{chrom}}_{config['name']}.missing_mask.bed.gz.tbi"
    run:
        intermediate_file = f"{out_path}/missing_mask/{wildcards.chrom}_chrom.bed"
        shell("grep -w {wildcards.chrom} {input[1]} > {intermediate_file}")
        out = f"{out_path}/missing_mask/{wildcards.chrom}_{config['name']}.missing_mask.bed"
        tmp_chrom = f"{out_path}/missing_mask/{wildcards.chrom}_callable.bed"
        shell(f"bedextract {wildcards.chrom} {input[0]} > {tmp_chrom}")
        shell("bedops --difference {intermediate_file} {tmp_chrom} > {out}") # need to invert the mask from what is callable to what is missing
        shell("bgzip {out}")
        #shell("rm {intermediate_file}")
        #shell("rm {tmp_chrom}")
        shell("tabix -p bed {output[0]}")

rule set_for_smcpp:
    input: unrelated_samples=f"{out_path}/refpanel/unrelated-samples_{config['name']}.txt", pca_eigenval=f"{out_path}/refpanel/pca/unrelated_{config['name']}.eigenval"
    output: f"{out_path}/refpanel/smc/samples_{config['name']}.txt"
    run:
        unrelated_df = pl.read_csv(input['unrelated_samples'], has_header=False, separator="\t")
        unrelated_samples = set(unrelated_df[unrelated_df.columns[0]].to_list())
        path_to_clustered_labels = input['pca_eigenval'].replace(".eigenval", ".clustered_samples.tsv")
        clustered_df = pl.read_csv(path_to_clustered_labels, separator="\t")
        clustered_samples = set(clustered_df.filter(pl.col("pop") == "Pop0")["id"].to_list())
        selected_samples = unrelated_samples.intersection(clustered_samples)
        print(f"Number of unrelated samples: {len(unrelated_samples)}", flush=True)
        print(f"Number of samples in largest cluster: {len(clustered_samples)}", flush=True)
        print(f"Number of unrelated samples in largest cluster: {len(unrelated_samples.intersection(clustered_samples))}", flush=True)
        with open(output[0], "w") as f:
            f.write("\n".join(selected_samples))

checkpoint wait_for_smc_samples_set:
    input: f"{out_path}/refpanel/smc/samples_{config['name']}.txt"
    output: touch(f"{out_path}/refpanel/.checked_smc_samples_set.touch")

def aggregate_smc_estimate_inputs(wildcards):
    checkpoints.wait_for_smc_samples_set.get()
    smc_samples_path = f"{out_path}/refpanel/smc/samples_{config['name']}.txt"
    # Read the mosdepth summary file
    mdepth = pl.read_csv(f"{out_path}/mosdepth/all_summary_{config['name']}.tsv", has_header=False, separator="\t")
    
    samples_df = pl.read_csv(smc_samples_path, has_header=False, separator="\t")
    samples = samples_df[samples_df.columns[0]].to_list()

    print(f"Number of samples: {len(samples)}", flush=True)
    # Filter and sort the mosdepth DataFrame
    distinguished_samples = mdepth.filter(
        (pl.col("column_1") == "total") & (pl.col("column_7").is_in(samples))
    ).sort("column_4", descending=True)["column_7"].to_list() 
    assert len(distinguished_samples) > 15, "Less than 15 high-coverage samples"
    distinguished_samples = distinguished_samples[:15] #picking the 15 samples with highest depth

    return expand(f"{out_path}/refpanel/smc/{{chrom}}_{{dsample}}_{config['name']}.smc.gz", chrom=autosomal_chroms, dsample=distinguished_samples)


rule vcf2smc:
    input: 
        vcf=f"{out_path}/eagle/{{chrom}}_{config['name']}_highcov-notchimeric.phased.vcf.gz", 
        unrelated_samples=f"{out_path}/refpanel/smc/samples_{config['name']}.txt",
        tbi=f"{out_path}/eagle/{{chrom}}_{config['name']}_highcov-notchimeric.phased.vcf.gz.tbi",
        missing_mask=f"{out_path}/missing_mask/{{chrom}}_{config['name']}.missing_mask.bed.gz"
    output: 
        smc=f"{out_path}/refpanel/smc/{{chrom}}_{{dsample}}_{config['name']}.smc.gz"
    container: "docker://terhorst/smcpp:latest"
    shell:
        """
        cd /mnt/scratch/rodrigmu/marmoset-analyses
        echo "Current working directory: $(pwd)"
        echo "Listing files in current directory:"
        ls -l
        echo "Checking if samples file exists:"
        if [ ! -f {input.unrelated_samples} ]; then
            echo "Error: {input.unrelated_samples} does not exist."
            exit 1
        fi
        unrelated_samples=$(paste -sd, {input.unrelated_samples})
        smc++ vcf2smc -d {wildcards.dsample} {wildcards.dsample} {input.vcf} {output.smc} {wildcards.chrom} Pop0:$unrelated_samples -m {input.missing_mask}
        """

rule smc_estimate_all:
    input:
        aggregate_smc_estimate_inputs
    output: 
        out_dir=directory(f"{out_path}/refpanel/smc/unrelated_{config['name']}"), 
        model_json=f"{out_path}/refpanel/smc/unrelated_{config['name']}/model.final.json"
    container: "docker://terhorst/smcpp:latest"
    params: mut_rate=5e-9
    resources: threads=12
    shell:
        """
        cd /mnt/scratch/rodrigmu/marmoset-analyses
        smc++ estimate --cores {resources.threads} -o {output.out_dir} {params.mut_rate} {input}
        """

rule smc_estimate:
    input:
        [f"{out_path}/refpanel/smc/{chrom}_{{dsample}}_{config['name']}.smc.gz" for chrom in autosomal_chroms]
    output: 
        out_dir=directory(f"{out_path}/refpanel/smc/{{dsample}}_{config['name']}"), 
        model_json=f"{out_path}/refpanel/smc/{{dsample}}_{config['name']}/model.final.json"
    container: "docker://terhorst/smcpp:latest"
    params: mut_rate=5e-9
    resources: threads=12
    shell:
        """
        cd /mnt/scratch/rodrigmu/marmoset-analyses
        smc++ estimate --cores {resources.threads} -o {output.out_dir} {params.mut_rate} {input}
        """

def aggregate_smc_plot_inputs(wildcards):
    checkpoints.wait_for_smc_samples_set.get()
    smc_samples_path = f"{out_path}/refpanel/smc/samples_{config['name']}.txt"
    # Read the mosdepth summary file
    mdepth = pl.read_csv(f"{out_path}/mosdepth/all_summary_{config['name']}.tsv", has_header=False, separator="\t")
    
    samples_df = pl.read_csv(smc_samples_path, has_header=False, separator="\t")
    samples = samples_df[samples_df.columns[0]].to_list()

    print(f"Number of samples: {len(samples)}", flush=True)
    # Filter and sort the mosdepth DataFrame
    distinguished_samples = mdepth.filter(
        (pl.col("column_1") == "total") & (pl.col("column_7").is_in(samples))
    ).sort("column_4", descending=True)["column_7"][:15].to_list() #picking the three samples with highest depth

    return expand(f"{out_path}/refpanel/smc/{{dsample}}_{config['name']}/model.final.json", dsample=distinguished_samples)

rule smc_plot:
    input: aggregate_smc_plot_inputs
    output: f"{out_path}/refpanel/smc/dsamples_{config['name']}/model.final.pdf"
    container: "docker://terhorst/smcpp:latest"
    shell:
        """
        cd /mnt/scratch/rodrigmu/marmoset-analyses
        smc++ plot -c {output} {input}
        """

rule smc_plot_all:
    input: f"{out_path}/refpanel/smc/unrelated_{config['name']}/model.final.json"
    output: f"{out_path}/refpanel/smc/unrelated_{config['name']}/model.final.pdf"
    container: "docker://terhorst/smcpp:latest"
    shell:
        """
        cd /mnt/scratch/rodrigmu/marmoset-analyses
        smc++ plot -c {output} {input}
        """

## PYRHO

rule pyrho_make_table:
    input: f"{out_path}/refpanel/smc/unrelated_{config['name']}/model.final.json", f"{out_path}/refpanel/unrelated-samples_{config['name']}.txt"
    output: f"{out_path}/refpanel/pyrho/unrelated_{config['name']}/lookup_table.txt"
    params: mu=5e-9
    resources: threads=12
    run:
        path_set = input[1]
        set_df = pl.read_csv(path_set, separator="\t", has_header=False)
        n = 2*set_df.height #haploid N
        N = int(n*1.3)
        smcpp_file = input[0].replace(".json", ".csv")
        shell(f"pyrho make_table --samplesize {n} --approx --moran_pop_size {N} --numthreads {resources.threads} --mu {params.mu} --outfile {output} --smcpp_file {smcpp_file}")

rule pyrho_hyperparam:
    input: f"{out_path}/refpanel/pyrho/unrelated_{config['name']}/lookup_table.txt", f"{out_path}/refpanel/smc/unrelated_{config['name']}/model.final.json"
    output: f"{out_path}/refpanel/pyrho/unrelated_{config['name']}/hyperparam.txt"
    params: mu=5e-9
    resources: threads=6
    run:
        path_set = find_sset_samples(wildcards)
        set_df = pl.read_csv(path_set, separator="\t", has_header=False)
        n = 2*set_df.height
        N = int(n*1.3)
        smcpp_file = input[1].replace(".json", ".csv")
        shell(f"pyrho hyperparam --samplesize {n} --tablefile {input[0]} --mu {params.mu} --ploidy 2 --smcpp_file {smcpp_file} --outfile {output}")

rule pyrho_optimize:
    input: bcf =  f"{out_path}/refpanel/bcfs/{{chrom}}_{config['name']}_highcov-notchimeric.phased.unrelated.bcf", lookup=f"{out_path}/refpanel/pyrho/unrelated_{config['name']}/lookup_table.txt" #,hyperparam = f"{out_path}/pyrho/{{sset}}_{config['name']}/hyperparam.txt"
    output: f"{out_path}/refpanel/pyrho/{{chrom}}/{config['name']}_optimized.txt"
    resources: threads=6
    run:
        #hyper = pl.read_csv(input.hyperparam, separator="\t", has_header=True)
        #min_l2_row = hyper.sort("L2").head(1)
        #windowsize = str(min_l2_row["Window_Size"].item())
        #blockpenalty = str(min_l2_row["Block_Penalty"].item())
        windowsize = "50"
        blockpenalty = "50"
        shell("pyrho optimize --vcffile {input.bcf} --windowsize {windowsize} --blockpenalty {blockpenalty} --tablefile {input.lookup} --ploidy 2 --outfile {output} --numthreads {resources.threads} --logfile -") # ploidy 2 means unphased