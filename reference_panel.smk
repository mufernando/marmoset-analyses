import polars as pl
import math
import sys
import os
import altair as alt
import zarr
import itertools
import shutil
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
ibis_ped_out = [f"{out_path}/refpanel/ibis/compare_ibis_ped_{config['name']}.ipynb"]

# PCA output files
pca_out = [f"{out_path}/refpanel/pca/{sset}_{config['name']}.eigenval" for sset in ["all", "unrelated", "downsampled"]]
pca_plots_out = [f"{out_path}/refpanel/pca/{sset}_{config['name']}.ipynb" for sset in ["all", "unrelated", "downsampled"]]

# HaploNet output
haplonet_out = [f"{out_path}/refpanel/haplonet/pca_{config['name']}.eigenvec"] + [f"{out_path}/refpanel/haplonet/admix_{config['name']}.k{k}.q" for k in [2, 3, 4, 5, 6]]
haplonet_pca_plot = [f"{out_path}/refpanel/haplonet/pca_{config['name']}.ipynb"]

admixture_out = [f"{out_path}/refpanel/admixture/CV_all_{config['name']}.pdf"]

smc_pops = ["CIEA", "NEPRC", "JHU"]
# number of distinguished samples per group; SMC_MIN_DSAMPLES guards against a group
# that is too small to be worth estimating at all
SMC_N_DSAMPLES = 5
SMC_MIN_DSAMPLES = 4
# low-FROH subsets of a PCA cluster; the cut is FROH*1000 so it stays in the filename
SMC_FROH_CUTS = [50, 10]
smc_froh_groups = [f"lowroh{cut:03d}-cluster-{cluster}" for cut in SMC_FROH_CUTS for cluster in [0]]
# sample-type-excluded subsets of a PCA cluster (sample_type in the metadata table)
SMC_TISSUE_TYPES = ["Fibroblast", "Hair", "Skin", "Brain", "Blood", "Fingernail"]
smc_tissue_groups = [f"nofibroblast-cluster-{cluster}" for cluster in [0]]
# singleton-outlier-filtered subsets; mult is the multiple of the cluster's median
# singleton count above which a sample is dropped
SMC_SING_MULTS = [3]
smc_sing_groups = [f"nosing{m}-cluster-{cluster}" for m in SMC_SING_MULTS for cluster in [0]]
smc_grp_constraint = ("cluster-[0-9]+|pop-(" + "|".join(smc_pops) + ")"
                      "|lowroh[0-9]+-cluster-[0-9]+"
                      "|no(" + "|".join(t.lower() for t in SMC_TISSUE_TYPES) + ")-cluster-[0-9]+"
                      "|nosing[0-9]+-cluster-[0-9]+")
smc_out = [f"{out_path}/refpanel/smc/cluster-{cluster}_{config['name']}/model.final.pdf" for cluster in [0,1,2]] + [f"{out_path}/refpanel/smc/cluster-{cluster}_dsamples_{config['name']}/model.final.pdf" for cluster in [0,1,2]]
smc_out += [f"{out_path}/refpanel/smc/pop-{popu}_{config['name']}/model.final.pdf" for popu in smc_pops] + [f"{out_path}/refpanel/smc/pop-{popu}_dsamples_{config['name']}/model.final.pdf" for popu in smc_pops]
smc_out += [f"{out_path}/refpanel/smc/{grp}_{config['name']}/model.final.pdf" for grp in smc_froh_groups] + [f"{out_path}/refpanel/smc/{grp}_dsamples_{config['name']}/model.final.pdf" for grp in smc_froh_groups]
smc_out += [f"{out_path}/refpanel/smc/{grp}_{config['name']}/model.final.pdf" for grp in smc_tissue_groups] + [f"{out_path}/refpanel/smc/{grp}_dsamples_{config['name']}/model.final.pdf" for grp in smc_tissue_groups]
smc_out += [f"{out_path}/refpanel/smc/{grp}_{config['name']}/model.final.pdf" for grp in smc_sing_groups] + [f"{out_path}/refpanel/smc/{grp}_dsamples_{config['name']}/model.final.pdf" for grp in smc_sing_groups]

roh_out = [f"{out_path}/refpanel/roh/all_{config['name']}.froh.tsv"]

pyrho_out = [f"{out_path}/refpanel/pyrho/cluster-{cluster}_{config['name']}_{chrom}_optimized.txt" for cluster in [0,] for chrom in autosomal_chroms]

# kept explicit: adding a pop to smc_pops should not silently queue new GONE replicates
gone_groups = ["cluster-0", "pop-CIEA", "pop-NEPRC"]
GONE_NREPS = 10
GONE_NSNPS = 200_000
gone_out = [f"{out_path}/refpanel/gone/Output_Ne_{grp}_rep{rep}_{config['name']}"
            for grp in gone_groups for rep in range(GONE_NREPS)]
gone_agg_out = [f"{out_path}/refpanel/gone/Ne_all-runs_{config['name']}.tsv"]

zarr_out = [f"{out_path}/refpanel/zarr/{chrom}_{config['name']}.zarr" for chrom in autosomal_chroms]
zarr_acc_out = [f"{out_path}/refpanel/zarr/callable_{config['name']}.zarr/{chrom}" for chrom in autosomal_chroms]

het_out = [f"{out_path}/refpanel/het/{chrom}_{config['name']}.tot-het.tsv" for chrom in autosomal_chroms]
het_acc_out = [f"{out_path}/refpanel/het/computed_het_coverage.done"]

sweepfinder_out = [f"{out_path}/sweepfinder/cluster-{cluster}_{chrom}_{config['name']}_results.txt" for cluster in [0,1,2] for chrom in autosomal_chroms]
sweepfinder_out_top1 = [f"{out_path}/sweepfinder/cluster-{cluster}_{config['name']}_outliers-{cutoff}.bed" for cluster in [0,1,2] for cutoff in [50, 10, 5, 1]]
sweepfinder_out_top1_annotated = [f"{out_path}/sweepfinder/cluster-{cluster}_{config['name']}_outliers-{cutoff}.annotated.bed" for cluster in [0,1,2] for cutoff in [50, 10, 5, 1]]
sweep_plots = [f"{out_path}/sweepfinder/haplotypes_plots/cluster-{cluster}_{config['name']}_outliers-{cutoff}_bias-{bias}/finished.touch" for cluster in [0,1,2] for cutoff in [5, 1] for bias in [0,10_000_000]]

out_dadi_plot = [f"{out_path}/refpanel/dadi/all_{config['name']}_subset_{pair[0]}--{pair[1]}.no_mig.InferDM.pdf" for pair in itertools.combinations(["CIEA","NEPRC","WNPRC","WNPRC-A"],2)]

out_ld = [f"{out_path}/refpanel/ld/{chrom}_{config['name']}_ld-decay.pdf" for chrom in autosomal_chroms[:1]]
ld_pops = ["CIEA","NEPRC", "WNPRC-A", "WNPRC", "JHU", "NIH", "SNPRC","all"]

out_fst = [ f"{out_path}/refpanel/fst/unrelated_{config['name']}.fst.summary"]
out_sift = [f"{out_path}/refpanel/sift/{chrom}_{config['name']}.unfiltered.sift.allele-counts_pred.tsv" for chrom in autosomal_chroms[:10]]

# win size: number of windows to draw
MOMENTS_WINDOWS = {4_000_000: 400, 20_000_000: 60}
moments_dir = f"{out_path}/moments/win-{{win_size}}"
moments_out = [f"{out_path}/moments/win-{win}/vcf/CIEA-NEPRC_{num:04d}.vcf.gz" for win, num_windows in MOMENTS_WINDOWS.items() for num in range(num_windows)] + [f"{out_path}/moments/win-{win}/vcf/CIEA-NEPRC_all.vcf.gz" for win in MOMENTS_WINDOWS]
moments_rec_map_out = [f"{out_path}/moments/win-{win}/rec_map/cluster-0_{chrom}.map" for win in MOMENTS_WINDOWS for chrom in autosomal_chroms]
moments_cm_out = [f"{out_path}/moments/win-{win}/regions/regions_cM.pdf" for win in MOMENTS_WINDOWS]

rule all:
    input: 
        moments_rec_map_out, moments_cm_out,moments_out, moments_cm_out, pca_out, gone_out, out_sift, roh_out, smc_out #ibis_out, unrelated_out, snps_in_ref_panel, pca_out, pca_plots_out, haplonet_out, haplonet_pca_plot, eagle_out, ibis_ped_out, gone_out, smc_out, zarr_out, zarr_acc_out, het_out, het_acc_out, sweepfinder_out, out_dadi_plot, sweepfinder_out_top1, sweepfinder_out_top1_annotated, admixture_out, out_fst, out_sift, sweep_plots, pyrho_out, moments_out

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
    input: f"{out_path}/vcfs/chr20_{config['name']}.unfiltered.vcf.gz"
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
        bed=f"{out_path}/refpanel/plink/all_{config['name']}.bed",
        fam=f"{out_path}/refpanel/plink/all_{config['name']}.fam",
        bim=f"{out_path}/refpanel/plink/all_{config['name']}.bim"
    run:
        tmp_filelist = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'filelist.txt')
        with open(tmp_filelist, 'w') as f:
            for bed in input.plink_beds:
                f.write(f"{bed.replace('.bed', '')}\n")
        plink_prefix_out = os.path.splitext(output["bed"])[0]
        shell(f"plink --threads 2 --memory 20000 --merge-list {tmp_filelist} --make-bed --out {plink_prefix_out}")

rule run_king:
    input:
        bed=f"{out_path}/refpanel/plink/all_{config['name']}.bed",
        fam=f"{out_path}/refpanel/plink/all_{config['name']}.fam",
        bim=f"{out_path}/refpanel/plink/all_{config['name']}.bim"
    output:
        king=f"{out_path}/refpanel/king/all_{config['name']}.kin0"
    params:
        maf=0.01,
        hwe=0.01
    run:
        input_root = os.path.splitext(input["bed"])[0]
        out_root = os.path.splitext(output["king"])[0]
        shell("plink2 --memory 10000 --threads 2 --bfile {input_root} --maf {params.maf} --hwe {params.hwe} --make-king-table --out {out_root}")

rule ibis:
    input:
        bed=f"{out_path}/refpanel/plink/{{chrom}}_{config['name']}.bed",
        fam=f"{out_path}/refpanel/plink/{{chrom}}_{config['name']}.fam",
        bim=f"{out_path}/refpanel/plink/{{chrom}}_{config['name']}.bim"
    output:
        ibd = f"{out_path}/refpanel/ibis/{{chrom}}_{config['name']}.seg"
    resources: threads=4
    params:
        maf=0.01, hwe=0.01, er=0.006
    run:
        input_root = os.path.splitext(input["bed"])[0]
        out = os.path.splitext(output["ibd"])[0]
        tmp_bfile = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'temp')
        shell("plink --memory 10000 --threads {resources.threads} --bfile {input_root} --maf {params.maf} --hwe {params.hwe} --make-bed --out {tmp_bfile}")
        shell("ibis {tmp_bfile}.bed {tmp_bfile}.bim {tmp_bfile}.fam -t {resources.threads} -errorRate {params.er} -ibd2 -mL2 3 -hbd -printCoef -f {out}")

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
    
rule compare_ibis_ped:
    input:
        ibis_coef = f"{out_path}/refpanel/ibis/kinship_coefficients_{config['name']}.coef", king=f"{out_path}/refpanel/king/all_{config['name']}.kin0"
    output:
        f"{out_path}/refpanel/ibis/compare_ibis_ped_{config['name']}.ipynb"
    run:
        ibis_incoef = f"{out_path}/refpanel/ibis/chr1_{config['name']}.incoef"
        trios_outpath = output[0].replace(f"compare_ibis_ped_{config['name']}.ipynb", "trios/")
        shell("papermill scripts/compare_ibis_ped.ipynb {output} -p ibis_coef_path {input.ibis_coef} -p trios_outpath {trios_outpath} -p incoef_path {ibis_incoef} -p king_path {input.king}")

rule get_unrelated_set:
    input: ibis_coef = f"{out_path}/refpanel/ibis/kinship_coefficients_{config['name']}.coef"
    output: f"{out_path}/refpanel/unrelated-samples_{config['name']}.txt"
    params:
        kinship_threshold = 0.0625,
    run:
        ftemp = tempfile.NamedTemporaryFile()
        shell("papermill scripts/find_unrelated_set.ipynb {ftemp.name} -p path_ibis_input {input[0]} -p path_independent_out {output[0]} -p kinship_threshold {params.kinship_threshold}")

## Down-sampling the unrelated set to a max number of individuals per recoded_source
rule get_downsampled_set:
    input:
        unrelated_samples = f"{out_path}/refpanel/unrelated-samples_{config['name']}.txt",
        demo = "data/meta/recoded_demo.tsv"
    output: f"{out_path}/refpanel/downsampled-samples_{config['name']}.txt"
    params:
        max_per_source = 5
    run:
        unrelated_df = pl.read_csv(input.unrelated_samples, separator="\t", has_header=False, new_columns=["id"])
        demo_df = pl.read_csv(input.demo, separator="\t", has_header=True).select(["id", "recoded_source"])
        selected_df = (unrelated_df.join(demo_df, on="id", how="left")
                       .drop_nulls("recoded_source")
                       .sort(["recoded_source", "id"])
                       .group_by("recoded_source", maintain_order=True)
                       .head(params.max_per_source))
        print(selected_df.group_by("recoded_source").len().sort("recoded_source"))
        selected_df.select(["id"]).write_csv(output[0], separator="\t", include_header=False)

def get_sset_fname(wildcards):
    if wildcards.sset == "all":
        return f"{out_path}/ssets/highcov_notchimeric_samples_{config['name']}.txt"
    elif wildcards.sset == "unrelated":
        return f"{out_path}/refpanel/unrelated-samples_{config['name']}.txt"
    elif wildcards.sset == "downsampled":
        return f"{out_path}/refpanel/downsampled-samples_{config['name']}.txt"
    elif wildcards.sset.startswith("smc-cluster-"):
        cluster = wildcards.sset.split("-")[-1]
        return f"{out_path}/refpanel/smc/cluster-{cluster}_samples_{config['name']}.txt"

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
    output: f"{out_path}/refpanel/bcfs/{{chrom}}_{config['name']}_highcov-notchimeric.phased.unrelated.bcf"
    run:
        shell(f"bcftools view -S {input.unrelated_samples} {input.input_vcf} -Ob -o {output}")

rule haplonet_samples:
    input:
        bcf = f"{out_path}/refpanel/bcfs/chr1_{config['name']}_highcov-notchimeric.phased.unrelated.bcf"
    output:
        samples = f"{out_path}/refpanel/haplonet/{config['name']}.samples"
    run:
        shell(f"bcftools query -l {input.bcf} > {output}")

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
        shell(f"haplonet pca --filelist {tmp_filelist} --threads {resources.threads} --n_eig 30 --out {out_root}")

rule modify_haplonet_pca_files:
    input: eigenvecs=f"{out_path}/refpanel/haplonet/pca_{config['name']}.eigenvecs",samples=f"{out_path}/refpanel/haplonet/{config['name']}.samples" 
    output:
        eigenval = f"{out_path}/refpanel/haplonet/pca_{config['name']}.eigenval",
        eigenvec = f"{out_path}/refpanel/haplonet/pca_{config['name']}.eigenvec"
    run:
        shell(f"paste -d ' ' {input.samples} {input.samples} {input.eigenvecs}  > {output.eigenvec}") # FID, SID, PCS
        #shell(f"sed -i 's/ /\\t/g' {output.eigenvec}")
        path_eigenval = input.eigenvecs.replace(".eigenvecs", ".eigenval")
        path_eigenvals = path_eigenval+"s"
        shell(f"cp {path_eigenvals} {path_eigenval}")

rule plot_haplonet_pca:
    input:
        eigenval = f"{out_path}/refpanel/haplonet/pca_{config['name']}.eigenval",
    output:
        plotted_ipynb = f"{out_path}/refpanel/haplonet/pca_{config['name']}.ipynb"
    run:
        shell(f"papermill scripts/plot_plink_pca.ipynb {output['plotted_ipynb']} -p path_eigenval {input.eigenval}")

rule haplonet_admix:
    input: expand(f"{out_path}/refpanel/haplonet/{{chrom}}_{config['name']}.loglike.npy", chrom=autosomal_chroms)
    output: f"{out_path}/refpanel/haplonet/admix_{config['name']}.k{{k}}.q"
    resources: threads=6
    run:
        k = wildcards.k
        out_root = output[0].replace(".q", "")
        tmp_filelist = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'haplonet.filelist')
        with open(tmp_filelist, 'w') as f:
            for fname in input:
                f.write(f"{fname}\n")
        shell(f"haplonet admix --filelist {tmp_filelist} --K {k} --threads {resources.threads} --seed 123 --out {out_root}")

## ADMIXTURE

rule get_unrelated_pruned_plink:
    input:
        bed=f"{out_path}/refpanel/plink/all_{config['name']}.bed",
        fam=f"{out_path}/refpanel/plink/all_{config['name']}.fam",
        bim=f"{out_path}/refpanel/plink/all_{config['name']}.bim",
        unrelated_samples=f"{out_path}/refpanel/unrelated-samples_{config['name']}.txt"
    output: f"{out_path}/refpanel/admixture/all_{config['name']}.bed"
    run:
        input_root = os.path.splitext(input["bed"])[0]
        # the pruning intermediates go to a scratch dir: writing them next to the
        # (temp) input bfile leaves undeclared files that later runs can pick up stale
        tmp_dir = tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp")
        prune_root = os.path.join(tmp_dir, "all")
        pruned_root = f"{prune_root}_pruned"
        out_root = os.path.splitext(output[0])[0]
        shell(f"plink --threads 4 --memory 20000 --bfile {input_root} --indep-pairwise 100 10 0.2 --out {prune_root}")
        shell(f"plink --threads 4 --memory 20000 --bfile {input_root} --extract {prune_root}.prune.in --make-bed --out {pruned_root}")
        shell(f"plink --threads 4 --memory 20000 --bfile {pruned_root} --keep-fam {input.unrelated_samples} --make-bed --out {out_root}")
        shell(f"rm -rf {tmp_dir}")

rule cross_validation_admixture:
    input:
        bed= f"{out_path}/refpanel/admixture/all_{config['name']}.bed"
    output:
        cv_output = f"{out_path}/refpanel/admixture/all_{config['name']}_{{K}}.out",
        P_output = f"{out_path}/refpanel/admixture/all_{config['name']}.{{K}}.P",
        Q_output = f"{out_path}/refpanel/admixture/all_{config['name']}.{{K}}.Q"
    run:
        PQ_prefix=f"all_{config['name']}"
        shell(f"admixture --cv {input.bed} {wildcards.K} | tee {output.cv_output}")
        shell(f"mv {PQ_prefix}.{wildcards.K}.P {output.P_output}")
        shell(f"mv {PQ_prefix}.{wildcards.K}.Q {output.Q_output}")

rule merge_and_plot_cv:
    input:
        [f"{out_path}/refpanel/admixture/all_{config['name']}_{K}.out" for K in range(1,10)]
    output:
        tsv=f"{out_path}/refpanel/admixture/CV_all_{config['name']}.tsv",
        pdf=f"{out_path}/refpanel/admixture/CV_all_{config['name']}.pdf"
    run:
        shell(f"rm -f tmp_cv_filtered_{config['name']}.out")
        for f in input:
            shell(f"grep -h CV {f} >> tmp_cv_filtered_{config['name']}.out")
        k,cv = read_admixture_cv(f"tmp_cv_filtered_{config['name']}.out")
        df = pl.DataFrame({"K": k, "CV": cv})
        min_cv = df.min("CV") - 0.005
        max_cv = df.max("CV") + 0.005
        chart = alt.Chart(df).mark_line(point=True).encode(
            x=alt.X('K:O', title='Number of Clusters (K)'),
            y=alt.Y('CV:Q', title='Cross-Validation Error', scale=alt.Scale(domain=[min_cv, max_cv])),
            tooltip=['K', 'CV']
        )
        # Save the plot
        df.write_csv(output.tsv)
        chart.properties(width=600, height=400).save(output.pdf)

## SMC stuff


rule index_for_vcf2smc:
    input: f"{out_path}/eagle/{{chrom}}_{config['name']}_highcov-notchimeric.phased.vcf.gz"
    output: f"{out_path}/eagle/{{chrom}}_{config['name']}_highcov-notchimeric.phased.vcf.gz.tbi"
    run:
        shell("tabix -p vcf {input}")

rule missing_mask:
    input: f"output/callable/gvcf/high-cov_5.mappable.callable.bed", f"data/ref/chroms.bed"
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
    wildcard_constraints: grp="cluster-[0-9]+"
    input: unrelated_samples=f"{out_path}/refpanel/unrelated-samples_{config['name']}.txt", pca_eigenval=f"{out_path}/refpanel/pca/unrelated_{config['name']}.eigenval", plot_pca=f"{out_path}/refpanel/pca/unrelated_{config['name']}.ipynb"
    output: f"{out_path}/refpanel/smc/{{grp}}_samples_{config['name']}.txt"
    run:
        unrelated_df = pl.read_csv(input['unrelated_samples'], has_header=False, separator="\t")
        unrelated_samples = set(unrelated_df[unrelated_df.columns[0]].to_list())
        path_to_clustered_labels = input['pca_eigenval'].replace(".eigenval", ".clustered_samples.tsv")
        clustered_df = pl.read_csv(path_to_clustered_labels, separator="\t")
        cluster_label = f"Pop{wildcards.grp.split('-')[-1]}"
        clustered_samples = set(clustered_df.filter(pl.col("pop") == cluster_label)["id"].to_list())
        selected_samples = unrelated_samples.intersection(clustered_samples)
        print(f"Number of unrelated samples: {len(unrelated_samples)}", flush=True)
        print(f"Number of samples in largest cluster: {len(clustered_samples)}", flush=True)
        print(f"Number of unrelated samples in largest cluster: {len(unrelated_samples.intersection(clustered_samples))}", flush=True)
        with open(output[0], "w") as f:
            f.write("\n".join(selected_samples))

## Per-population (recoded_source) sample sets for smc++, unrelateds only
rule set_for_smcpp_pop:
    input:
        # ancient: keep the smc sample definitions pinned to the unrelated set the
        # existing runs used; refresh it deliberately, not as a side effect of a
        # temp() plink rebuild triggered by some other target
        unrelated_samples = ancient(f"{out_path}/refpanel/unrelated-samples_{config['name']}.txt"),
        demo = "data/meta/recoded_demo.tsv"
    output: f"{out_path}/refpanel/smc/pop-{{popu}}_samples_{config['name']}.txt"
    params: min_samples = SMC_MIN_DSAMPLES
    wildcard_constraints: popu = "|".join(smc_pops)
    run:
        unrelated_df = pl.read_csv(input.unrelated_samples, separator="\t", has_header=False, new_columns=["id"])
        demo_df = pl.read_csv(input.demo, separator="\t", has_header=True).select(["id", "recoded_source"])
        selected_df = (unrelated_df.join(demo_df, on="id", how="left")
                       .filter(pl.col("recoded_source") == wildcards.popu)
                       .sort("id"))
        print(f"Number of unrelated {wildcards.popu} samples: {selected_df.height}", flush=True)
        assert selected_df.height >= params.min_samples, f"Fewer than {params.min_samples} unrelated samples for {wildcards.popu}"
        selected_df.select(["id"]).write_csv(output[0], separator="\t", include_header=False)

## ROH on the reference panel, used to build low-FROH sample sets below.
## Own plink files: reusing output/refpanel/plink/* would re-derive the unrelated set and PCA clusters.
## Window parameters scaled to ~23M autosomal SNPs (~1 per 117 bp).
rule vcf_to_plink_roh:
    input: f"{out_path}/eagle/{{chrom}}_{config['name']}_highcov-notchimeric.phased.vcf.gz"
    output:
        bed=temp(f"{out_path}/refpanel/roh/plink/{{chrom}}_{config['name']}.bed"),
        fam=temp(f"{out_path}/refpanel/roh/plink/{{chrom}}_{config['name']}.fam"),
        bim=temp(f"{out_path}/refpanel/roh/plink/{{chrom}}_{config['name']}.bim")
    wildcard_constraints: chrom="chr[0-9]+"
    resources: threads=2
    run:
        out = os.path.splitext(output["bed"])[0]
        shell("plink --threads {resources.threads} --memory 10000 --vcf {input[0]} "
              "--allow-extra-chr --set-missing-var-ids '@:#\$1,\$2' --make-bed --out " + out)

## ROH are called per chromosome and concatenated; they cannot span chromosomes,
## so this is equivalent to calling on a merged bfile and avoids a 23M-variant merge.
rule plink_roh_chrom:
    input:
        bed=f"{out_path}/refpanel/roh/plink/{{chrom}}_{config['name']}.bed",
        fam=f"{out_path}/refpanel/roh/plink/{{chrom}}_{config['name']}.fam",
        bim=f"{out_path}/refpanel/roh/plink/{{chrom}}_{config['name']}.bim"
    output: hom=f"{out_path}/refpanel/roh/{{chrom}}_{config['name']}.hom"
    wildcard_constraints: chrom="chr[0-9]+"
    resources: threads=2
    run:
        input_root = os.path.splitext(input["bed"])[0]
        out_root = os.path.splitext(output["hom"])[0] + ".tmp"
        shell("plink --threads {resources.threads} --memory 20000 --bfile " + input_root +
              " --allow-extra-chr --homozyg"
              " --homozyg-snp 1000 --homozyg-kb 1000 --homozyg-density 100 --homozyg-gap 1000"
              " --homozyg-window-snp 1000 --homozyg-window-het 3 --homozyg-window-missing 30"
              " --homozyg-window-threshold 0.05"
              " --out " + out_root)
        # plink pads .hom into fixed-width columns; squeeze to a real tsv
        shell(f"tr -s ' ' '\\t' < {out_root}.hom | sed 's/^\\t//' > {output.hom}")
        shell(f"rm -f {out_root}.hom {out_root}.hom.indiv {out_root}.hom.summary {out_root}.log {out_root}.nosex")

rule froh_refpanel:
    input:
        hom=[f"{out_path}/refpanel/roh/{chrom}_{config['name']}.hom" for chrom in autosomal_chroms],
        roster=f"{out_path}/ssets/highcov_notchimeric_samples_{config['name']}.txt"
    output: froh=f"{out_path}/refpanel/roh/all_{config['name']}.froh.tsv"
    run:
        # denominator: total autosomal span of the assembly
        autosome_bp = chrom_sizes.filter(pl.col("chromosome").is_in(autosomal_chroms))["size"].sum()
        hom = pl.concat([pl.read_csv(f, separator="\t") for f in input.hom])
        per_sample = (hom.group_by("IID")
                         .agg(sum_roh_kb=pl.sum("KB"), count_roh=pl.len())
                         .with_columns(froh=1000 * pl.col("sum_roh_kb") / autosome_bp))
        # samples with no called ROH are absent from the .hom files; carry them at froh=0
        roster = pl.read_csv(input.roster, has_header=False, separator="\t",
                             new_columns=["IID"]).select("IID")
        per_sample = (roster.join(per_sample, on="IID", how="left")
                            .with_columns(pl.col("sum_roh_kb").fill_null(0.0),
                                          pl.col("count_roh").fill_null(0),
                                          pl.col("froh").fill_null(0.0))
                            .sort("froh"))
        print(f"Autosomal span: {autosome_bp} bp; {per_sample.height} samples", flush=True)
        print(per_sample.select("froh").describe(), flush=True)
        per_sample.write_csv(output.froh, separator="\t")

## Low-FROH subset of a PCA cluster. {cut} is FROH*1000, so lowroh050 == FROH < 0.05.
rule set_for_smcpp_lowroh:
    input:
        cluster_samples=ancient(f"{out_path}/refpanel/smc/cluster-{{c}}_samples_{config['name']}.txt"),
        froh=f"{out_path}/refpanel/roh/all_{config['name']}.froh.tsv"
    output: f"{out_path}/refpanel/smc/lowroh{{cut}}-cluster-{{c}}_samples_{config['name']}.txt"
    params: min_samples = SMC_MIN_DSAMPLES
    wildcard_constraints: cut="[0-9]+", c="[0-9]+"
    run:
        cutoff = int(wildcards.cut) / 1000
        cluster_df = pl.read_csv(input.cluster_samples, has_header=False, separator="\t",
                                 new_columns=["IID"])
        froh_df = pl.read_csv(input.froh, separator="\t").select(["IID", "froh"])
        joined = cluster_df.join(froh_df, on="IID", how="left")
        missing = joined.filter(pl.col("froh").is_null())["IID"].to_list()
        assert not missing, f"No FROH estimate for {len(missing)} cluster-{wildcards.c} samples: {missing}"
        selected_df = joined.filter(pl.col("froh") < cutoff).sort("IID")
        print(f"cluster-{wildcards.c}: {cluster_df.height} samples, "
              f"{selected_df.height} with FROH < {cutoff}", flush=True)
        assert selected_df.height >= params.min_samples, \
            f"Only {selected_df.height} samples with FROH < {cutoff} in cluster-{wildcards.c}"
        selected_df.select(["IID"]).write_csv(output[0], separator="\t", include_header=False)

## PCA cluster with one sample_type removed, e.g. nofibroblast-cluster-0.
## Note this is close to a colony filter in practice: in cluster-0 every WNPRC and
## NEPRC sample is Fibroblast, so excluding fibroblasts also drops those colonies.
rule set_for_smcpp_notissue:
    input:
        cluster_samples=ancient(f"{out_path}/refpanel/smc/cluster-{{c}}_samples_{config['name']}.txt"),
        # no rule produces this; it is maintained by scripts/collate_metadata.ipynb
        sample_types=ancient(f"{out_path}/recoded-source_added-sample-type_metadata.tsv")
    output: f"{out_path}/refpanel/smc/no{{stype}}-cluster-{{c}}_samples_{config['name']}.txt"
    params: min_samples = SMC_MIN_DSAMPLES
    wildcard_constraints:
        stype="|".join(t.lower() for t in SMC_TISSUE_TYPES),
        c="[0-9]+"
    run:
        cluster_df = pl.read_csv(input.cluster_samples, has_header=False, separator="\t",
                                 new_columns=["IID"])
        types_df = (pl.read_csv(input.sample_types, separator="\t")
                      .select(["sample", "sample_type"])
                      .rename({"sample": "IID"}))
        joined = cluster_df.join(types_df, on="IID", how="left")
        missing = joined.filter(pl.col("sample_type").is_null())["IID"].to_list()
        assert not missing, f"No sample_type for {len(missing)} cluster-{wildcards.c} samples: {missing}"
        selected_df = (joined.filter(pl.col("sample_type").str.to_lowercase() != wildcards.stype)
                             .sort("IID"))
        dropped = joined.height - selected_df.height
        assert dropped > 0, f"No {wildcards.stype} samples found in cluster-{wildcards.c}"
        print(f"cluster-{wildcards.c}: {joined.height} samples, dropped {dropped} "
              f"{wildcards.stype}, kept {selected_df.height}", flush=True)
        print(selected_df.group_by("sample_type").len().sort("sample_type"), flush=True)
        assert selected_df.height >= params.min_samples, \
            f"Only {selected_df.height} non-{wildcards.stype} samples in cluster-{wildcards.c}"
        selected_df.select(["IID"]).write_csv(output[0], separator="\t", include_header=False)

## Per-sample singleton counts within a cluster. Samples whose private-variant load is
## far above the rest inflate SMC++'s recent-epoch Ne, so they get dropped below.
## Counted on the same chromosomes vcf2smc uses.
rule singleton_counts_chrom:
    input:
        vcf=f"{out_path}/eagle/{{chrom}}_{config['name']}_highcov-notchimeric.phased.vcf.gz",
        samples=ancient(f"{out_path}/refpanel/smc/cluster-{{c}}_samples_{config['name']}.txt")
    output: f"{out_path}/refpanel/singletons/{{chrom}}_cluster-{{c}}_{config['name']}.counts.tsv"
    wildcard_constraints: chrom="chr[0-9]+", c="[0-9]+"
    run:
        stats = output[0] + ".stats"
        shell(f"bcftools view -S {input.samples} --force-samples {input.vcf} -Ou | "
              f"bcftools view -m2 -M2 -v snps -Ou | bcftools stats -s - > {stats}")
        # the '# PSC' comment names each column, and its tab offsets line up with the
        # PSC data rows, so the nSingletons index can be read off rather than hardcoded
        col, rows = None, []
        for line in open(stats):
            if line.startswith("# PSC") and "nSingletons" in line:
                col = next(i for i, f in enumerate(line.split("\t")) if "nSingletons" in f)
            elif line.startswith("PSC\t"):
                f = line.rstrip("\n").split("\t")
                rows.append((f[2], int(f[col])))
        assert col is not None and rows, f"no PSC block in {stats}"
        with open(output[0], "w") as fh:
            fh.write("sample\tn_singletons\n")
            for sample, n in sorted(rows):
                fh.write(f"{sample}\t{n}\n")
        shell(f"rm -f {stats}")

rule set_for_smcpp_nosing:
    input:
        cluster_samples=ancient(f"{out_path}/refpanel/smc/cluster-{{c}}_samples_{config['name']}.txt"),
        counts=[f"{out_path}/refpanel/singletons/{chrom}_cluster-{{c}}_{config['name']}.counts.tsv"
                for chrom in autosomal_chroms[:5]]
    output:
        samples=f"{out_path}/refpanel/smc/nosing{{mult}}-cluster-{{c}}_samples_{config['name']}.txt",
        outliers=f"{out_path}/refpanel/singletons/outliers_nosing{{mult}}-cluster-{{c}}_{config['name']}.tsv"
    params: min_samples = SMC_MIN_DSAMPLES
    wildcard_constraints: mult="[0-9]+", c="[0-9]+"
    run:
        counts = (pl.concat([pl.read_csv(f, separator="\t") for f in input.counts])
                    .group_by("sample").agg(n_singletons=pl.sum("n_singletons")))
        cluster_df = pl.read_csv(input.cluster_samples, has_header=False, separator="\t",
                                 new_columns=["sample"])
        joined = cluster_df.join(counts, on="sample", how="left")
        missing = joined.filter(pl.col("n_singletons").is_null())["sample"].to_list()
        assert not missing, f"No singleton count for {len(missing)} samples: {missing}"
        median = joined["n_singletons"].median()
        threshold = int(wildcards.mult) * median
        flagged = joined.filter(pl.col("n_singletons") > threshold).sort("n_singletons", descending=True)
        kept = joined.filter(pl.col("n_singletons") <= threshold).sort("sample")
        print(f"cluster-{wildcards.c}: median {median:,.0f} singletons, threshold {threshold:,.0f} "
              f"({wildcards.mult}x median), dropped {flagged.height}, kept {kept.height}", flush=True)
        (flagged.with_columns(cluster_median=median, threshold=threshold,
                              ratio_to_median=pl.col("n_singletons") / median)
                .write_csv(output.outliers, separator="\t"))
        assert kept.height >= params.min_samples, \
            f"Only {kept.height} samples left in cluster-{wildcards.c} after dropping singleton outliers"
        kept.select(["sample"]).write_csv(output.samples, separator="\t", include_header=False)

checkpoint wait_for_smc_samples_set:
    input: f"{out_path}/refpanel/smc/{{grp}}_samples_{config['name']}.txt"
    output: touch(f"{out_path}/refpanel/smc/checked_{{grp}}_samples_set.touch")

def aggregate_smc_estimate_inputs(wildcards):
    checkpoints.wait_for_smc_samples_set.get(grp=wildcards.grp)
    smc_samples_path = f"{out_path}/refpanel/smc/{wildcards.grp}_samples_{config['name']}.txt"
    # Read the mosdepth summary file
    mdepth = pl.read_csv(f"{out_path}/mosdepth/all_summary_{config['name']}.tsv", has_header=False, separator="\t")
    
    samples_df = pl.read_csv(smc_samples_path, has_header=False, separator="\t")
    samples = samples_df[samples_df.columns[0]].to_list()

    print(f"Number of samples: {len(samples)}", flush=True)
    # Filter and sort the mosdepth DataFrame
    distinguished_samples = mdepth.filter(
        (pl.col("column_1") == "total") & (pl.col("column_7").is_in(samples))
    ).sort("column_4", descending=True)["column_7"].to_list()
    assert len(distinguished_samples) >= SMC_MIN_DSAMPLES, f"Fewer than {SMC_MIN_DSAMPLES} samples with depth info in {wildcards.grp}"
    distinguished_samples = distinguished_samples[:SMC_N_DSAMPLES] # samples with highest depth

    return expand(f"{out_path}/refpanel/smc/{wildcards.grp}_{{chrom}}_{{dsample}}_{config['name']}.smc.gz", 
                 chrom=autosomal_chroms[:5], 
                 dsample=distinguished_samples)


rule vcf2smc:
    input: 
        vcf=f"{out_path}/eagle/{{chrom}}_{config['name']}_highcov-notchimeric.phased.vcf.gz", 
        unrelated_samples=f"{out_path}/refpanel/smc/{{grp}}_samples_{config['name']}.txt",
        tbi=f"{out_path}/eagle/{{chrom}}_{config['name']}_highcov-notchimeric.phased.vcf.gz.tbi",
        missing_mask=f"{out_path}/missing_mask/{{chrom}}_{config['name']}.missing_mask.bed.gz"
    output: 
        smc=f"{out_path}/refpanel/smc/{{grp}}_{{chrom}}_{{dsample}}_{config['name']}.smc.gz"
    container: "docker://terhorst/smcpp:latest"
    wildcard_constraints: grp=smc_grp_constraint, chrom="chr[0-9XY]+"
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
        out_dir=directory(f"{out_path}/refpanel/smc/{{grp}}_{config['name']}"), 
        model_json=f"{out_path}/refpanel/smc/{{grp}}_{config['name']}/model.final.json"
    container: "docker://terhorst/smcpp:latest"
    params: mut_rate=5e-9
    resources: threads=4
    wildcard_constraints: grp=smc_grp_constraint
    shell:
        """
        cd /mnt/scratch/rodrigmu/marmoset-analyses
        smc++ estimate --cores {resources.threads} -o {output.out_dir} {params.mut_rate} {input}
        """

rule smc_estimate:
    input:
        [f"{out_path}/refpanel/smc/{{grp}}_{chrom}_{{dsample}}_{config['name']}.smc.gz" for chrom in autosomal_chroms[:5]]
    output: 
        out_dir=directory(f"{out_path}/refpanel/smc/{{grp}}_{{dsample}}_{config['name']}"), 
        model_json=f"{out_path}/refpanel/smc/{{grp}}_{{dsample}}_{config['name']}/model.final.json"
    container: "docker://terhorst/smcpp:latest"
    params: mut_rate=5e-9
    resources: threads=4
    wildcard_constraints: grp=smc_grp_constraint
    shell:
        """
        cd /mnt/scratch/rodrigmu/marmoset-analyses
        smc++ estimate --cores {resources.threads} -o {output.out_dir} {params.mut_rate} {input}
        """

def aggregate_smc_plot_inputs(wildcards):
    checkpoints.wait_for_smc_samples_set.get(grp=wildcards.grp)
    smc_samples_path = f"{out_path}/refpanel/smc/{wildcards.grp}_samples_{config['name']}.txt"
    # Read the mosdepth summary file
    mdepth = pl.read_csv(f"{out_path}/mosdepth/all_summary_{config['name']}.tsv", has_header=False, separator="\t")
    
    samples_df = pl.read_csv(smc_samples_path, has_header=False, separator="\t")
    samples = samples_df[samples_df.columns[0]].to_list()

    print(f"Number of samples: {len(samples)}", flush=True)
    # Filter and sort the mosdepth DataFrame
    distinguished_samples = mdepth.filter(
        (pl.col("column_1") == "total") & (pl.col("column_7").is_in(samples))
    ).sort("column_4", descending=True)["column_7"].to_list()
    assert len(distinguished_samples) >= SMC_MIN_DSAMPLES, f"Fewer than {SMC_MIN_DSAMPLES} samples with depth info in {wildcards.grp}"
    distinguished_samples = distinguished_samples[:SMC_N_DSAMPLES] # must match aggregate_smc_estimate_inputs

    return expand(f"{out_path}/refpanel/smc/{wildcards.grp}_{{dsample}}_{config['name']}/model.final.json", dsample=distinguished_samples)

rule smc_plot:
    input: aggregate_smc_plot_inputs
    output: f"{out_path}/refpanel/smc/{{grp}}_dsamples_{config['name']}/model.final.pdf"
    container: "docker://terhorst/smcpp:latest"
    wildcard_constraints: grp=smc_grp_constraint
    shell:
        """
        cd /mnt/scratch/rodrigmu/marmoset-analyses
        smc++ plot -c {output} {input}
        """

rule smc_plot_all:
    input: f"{out_path}/refpanel/smc/{{grp}}_{config['name']}/model.final.json"
    output: f"{out_path}/refpanel/smc/{{grp}}_{config['name']}/model.final.pdf"
    container: "docker://terhorst/smcpp:latest"
    wildcard_constraints: grp=smc_grp_constraint
    shell:
        """
        cd /mnt/scratch/rodrigmu/marmoset-analyses
        smc++ plot -c {output} {input}
        """


## SweepFinder2
rule get_sweepfinder_freqs:
    input: ref_vcf = f"{out_path}/eagle/{{chrom}}_{config['name']}_highcov-notchimeric.phased.vcf.gz", sample_set = f"{out_path}/refpanel/smc/cluster-{{cluster}}_samples_{config['name']}.txt", 
    output: f"{out_path}/sweepfinder/cluster-{{cluster}}_{{chrom}}_{config['name']}_freqfile.txt"
    run:
        tmp_vcf = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'tmp.vcf')
        shell(f"bcftools view -S {input.sample_set} {input.ref_vcf} -Ob -o {tmp_vcf}")
        shell("python scripts/vcf_to_sweepfinder.py {tmp_vcf} {output}")
        shell(f"rm {tmp_vcf}")

rule run_sweepfinder2:
    input: f"{out_path}/sweepfinder/cluster-{{cluster}}_{{chrom}}_{config['name']}_freqfile.txt"
    output: f"{out_path}/sweepfinder/cluster-{{cluster}}_{{chrom}}_{config['name']}_results.txt"
    params: sg = 25000
    run:
        shell("SweepFinder2 -sg {params.sg} {input} {output}")

rule transform_sweepfinder_results:
    input: f"{out_path}/sweepfinder/cluster-{{cluster}}_{{chrom}}_{config['name']}_results.txt"
    output: f"{out_path}/sweepfinder/cluster-{{cluster}}_{{chrom}}_{config['name']}_results.bed"
    wildcard_constraints: cluster="[0-9]+"
    params: sg = 25000
    run:
        chrsize = chrom_sizes.filter(pl.col("chromosome") == wildcards.chrom)["size"].item()
        #bed_ungz = os.path.splitext(output)[0]
        shell("./scripts/sweepfinder2_to_bed.awk -v chrom={wildcards.chrom} -v chrom_size={chrsize} -v window_size={params.sg} {input} > {output}")
        #shell("bgzip {bed_ungz}")
        #shell("tabix -p bed {output}")

rule concatenate_sweepfinder_results:
    input: [f"{out_path}/sweepfinder/cluster-{{cluster}}_{chrom}_{config['name']}_results.bed" for chrom in autosomal_chroms]
    output: f"{out_path}/sweepfinder/cluster-{{cluster}}_{config['name']}_results.bed"
    wildcard_constraints: cluster="[0-9]+"
    run:
        tmp_file = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'tmp.bed')
        shell("cat {input} > {tmp_file}")
        shell("sort -k1,1 -k2,2n {tmp_file} > {output}")
        shell("rm {tmp_file}")

rule get_sfinder_coverage:
    input: bed=f"{out_path}/sweepfinder/cluster-{{cluster}}_{config['name']}_results.bed", callable=f"{out_path}/callable/gvcf/all_10.mappable.callable.bed"
    output: f"{out_path}/sweepfinder/cluster-{{cluster}}_{config['name']}_results-covered-wins.bed"
    params: min_coverage = 0.6
    wildcard_constraints: cluster="[0-9]+"
    shell:
        """
        bedtools coverage -a {input.bed} -b {input.callable} | \
        awk '$NF >= {params.min_coverage}' > {output[0]}
        """

rule get_covered_sweepfinder_results:
    input: original=f"{out_path}/sweepfinder/cluster-{{cluster}}_{config['name']}_results.bed", covered=f"{out_path}/sweepfinder/cluster-{{cluster}}_{config['name']}_results-covered-wins.bed"
    output: f"{out_path}/sweepfinder/cluster-{{cluster}}_{config['name']}_results.covered.bed"
    wildcard_constraints: cluster="[0-9]+"
    run:
        shell("bedtools intersect -a {input.original} -b {input.covered} -f 1.0 -r > {output}")

rule extract_outlier_windows:
    input: f"{out_path}/sweepfinder/cluster-{{cluster}}_{config['name']}_results.covered.bed"
    output: f"{out_path}/sweepfinder/cluster-{{cluster}}_{config['name']}_outliers-{{cutoff}}.bed"
    wildcard_constraints: cutoff="[0-9]+"
    run:
        cutoff = (1000-int(wildcards.cutoff))/1000
        df = pl.read_csv(input[0], separator="\t", has_header=False, new_columns=["chrom", "start", "end", "LR", "alpha"])
        cutoff = df["LR"].quantile(cutoff)
        df.filter(pl.col("LR") > cutoff).select(["chrom", "start", "end", "LR"]).write_csv(output[0], separator="\t", include_header=False)

rule merge_outlier_windows:
    input: f"{out_path}/sweepfinder/cluster-{{cluster}}_{config['name']}_outliers-{{cutoff}}.bed"
    output: f"{out_path}/sweepfinder/cluster-{{cluster}}_{config['name']}_outliers-{{cutoff}}.merged.bed"
    run:
        shell("bedtools merge -i {input} > {output}")

rule plot_outlier_windows_haplotypes:
    input: f"{out_path}/sweepfinder/cluster-{{cluster}}_{config['name']}_outliers-{{cutoff}}.merged.bed"
    output: f"{out_path}/sweepfinder/haplotypes_plots/cluster-{{cluster}}_{config['name']}_outliers-{{cutoff}}_bias-{{bias}}/finished.touch"
    run:
        path_samples_to_use = output[0].replace("finished.touch", "samples_to_use.txt")
        path_good_samples = f"output/refpanel/smc/cluster-{wildcards.cluster}_samples_{config['name']}.txt"
        good_samples_df = pl.read_csv(path_good_samples, separator="\t", has_header=False, new_columns=["id"])
        n_down_sample = 12 if wildcards.cluster == "0" else 8
        good_samples = good_samples_df.write_csv(path_samples_to_use, separator="\t", include_header=False)#.sample(n=n_down_sample,seed=42)
        with open(input[0], "r") as bed_file:
            for line in bed_file:
                fields = line.strip().split("\t")
                chrom = fields[0]
                start = int(fields[1])
                end = int(fields[2])
                region = f"{chrom}:{start}-{end}"
                #path_vcf =f"output/vcfs/{chrom}_{config['name']}.unfiltered.vcf.gz" 
                path_vcf = f"output/eagle/{chrom}_{config['name']}_highcov-notchimeric.phased.vcf.gz"
                out_path = output[0].replace("finished.touch", f"{region}.pdf")
                out_ipynb = output[0].replace("finished.touch", f"{region}.ipynb")
                shell(f"papermill scripts/plot_haplotypes.ipynb {out_ipynb} -p region {region} -p path_vcf {path_vcf} -p path_good_samples {path_samples_to_use} -p out_path {out_path} -p bias {wildcards.bias} || true")
        shell(f"touch {output}")


rule subset_gtf:
    input: "data/ref/caljac4.ncbiRefSeq.gtf"
    output: f"data/ref/caljac4.subset.ncbiRefSeq.gtf"
    run:
        shell("awk '$3 == \"exon\" || $3 == \"CDS\"' {input} > {output}")

rule annotate_outlier_windows:
    input: bed=f"{out_path}/sweepfinder/cluster-{{cluster}}_{config['name']}_outliers-{{cutoff}}.bed", gtf="data/ref/caljac4.subset.ncbiRefSeq.gtf"
    output: f"{out_path}/sweepfinder/cluster-{{cluster}}_{config['name']}_outliers-{{cutoff}}.annotated.bed", f"{out_path}/sweepfinder/cluster-{{cluster}}_{config['name']}_outliers-{{cutoff}}.annotated.gene_ids"
    wildcard_constraints: cutoff="[0-9]+"
    run:
        shell("bedtools window -a {input.bed} -b {input.gtf} -w 1000 > {output[0]}")
        shell("sed -r 's/.+gene_id \\\"(.+)\\\"; transcript.+/\\1/' {output[0]} | sort | uniq > {output[1]}")


## GONE
# TODO: programatically install GONE (https://github.com/esrud/GONE)

rule gone_input_parameters_file:
    output: f"{out_path}/refpanel/gone/input_parameters.txt"
    resources: threads=8
    params: max_nchrom = 22
    run:
        tmp_file = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'input.txt')
        shell("wget -O {tmp_file} https://raw.githubusercontent.com/esrud/GONE/refs/heads/master/Linux/INPUT_PARAMETERS_FILE")
        shell("sed -i 's/threads=-99/threads={resources.threads}/g' {tmp_file}")
        shell(f"sed 's/maxNCHROM=-99/maxNCHROM={params.max_nchrom}/g' {tmp_file} > {output}")
        shell(f"rm {tmp_file}")

rule gone_flat_plink_files:
    input:
        bed_file = f"{out_path}/refpanel/plink/all_{config['name']}.bed",
        fam_file = f"{out_path}/refpanel/plink/all_{config['name']}.fam",
        bim_file = f"{out_path}/refpanel/plink/all_{config['name']}.bim",
        samples = f"{out_path}/refpanel/smc/{{grp}}_samples_{config['name']}.txt"
    output:
        ped_file = f"{out_path}/refpanel/gone/{{grp}}_rep{{rep}}_{config['name']}.ped",
        map_file = f"{out_path}/refpanel/gone/{{grp}}_rep{{rep}}_{config['name']}.map"
    wildcard_constraints: grp=smc_grp_constraint, rep="[0-9]+"
    params: nsnps = GONE_NSNPS
    run:
        input_root = os.path.splitext(input.bed_file)[0]
        out_root = os.path.splitext(output.ped_file)[0]
        # each replicate draws a different SNP subset; the seed keeps the draw re-derivable
        seed = 20250819 + int(wildcards.rep)
        shell("plink --memory 16000 --threads 2 --bfile {input_root} --keep-fam {input.samples} --mac 1 "
              "--thin-count {params.nsnps} --seed {seed} --recode tab --out {out_root}")

rule gone_run:
    input:
        input_params = f"{out_path}/refpanel/gone/input_parameters.txt",
        ped_file = f"{out_path}/refpanel/gone/{{grp}}_rep{{rep}}_{config['name']}.ped",
        map_file = f"{out_path}/refpanel/gone/{{grp}}_rep{{rep}}_{config['name']}.map"
    output:
        ne = f"{out_path}/refpanel/gone/Output_Ne_{{grp}}_rep{{rep}}_{config['name']}",
        d2 = f"{out_path}/refpanel/gone/Output_d2_{{grp}}_rep{{rep}}_{config['name']}"
    wildcard_constraints: grp=smc_grp_constraint, rep="[0-9]+"
    resources: cpus_per_task=8, runtime=240, mem_mb=16000
    run:
        # GONE.sh works entirely in $PWD using fixed filenames (data.ped, TEMPORARY_FILES, outfileLD, ...),
        # so every run needs its own directory or concurrent runs clobber each other.
        repo = "/mnt/scratch/rodrigmu/marmoset-analyses"
        rundir = tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp")
        root = f"{wildcards.grp}_rep{wildcards.rep}_{config['name']}"
        shell(f"ln -s {repo}/PROGRAMMES {rundir}/PROGRAMMES")
        shell(f"cp {repo}/GONE.sh {rundir}/GONE.sh && chmod +x {rundir}/GONE.sh")
        shell(f"cp {input.input_params} {rundir}/INPUT_PARAMETERS_FILE")
        shell(f"cp {input.ped_file} {rundir}/{root}.ped")
        shell(f"cp {input.map_file} {rundir}/{root}.map")
        shell(f"cd {rundir} && ./GONE.sh {root}")
        shell(f"mv {rundir}/Output_Ne_{root} {output.ne}")
        shell(f"mv {rundir}/Output_d2_{root} {output.d2}")
        shell(f"rm -rf {rundir}")

rule gone_aggregate:
    input: gone_out
    output: f"{out_path}/refpanel/gone/Ne_all-runs_{config['name']}.tsv"
    run:
        # Output_Ne_* starts with a one-line preamble ("Ne averages over N independent estimates.")
        # before the real header row, hence skip_rows=1
        dfs = []
        for fname in input:
            root = os.path.basename(fname).replace("Output_Ne_", "").replace(f"_{config['name']}", "")
            grp, rep = root.rsplit("_rep", 1)
            population = grp[len("pop-"):] if grp.startswith("pop-") else grp
            df = pl.read_csv(fname, separator="\t", skip_rows=1, has_header=True)
            dfs.append(df.with_columns(
                pl.lit(population).alias("population"),
                pl.lit(int(rep)).alias("rep"),
            ).select(["population", "rep"] + df.columns))
        out_df = pl.concat(dfs).sort(["population", "rep", "Generation"])
        print(out_df.group_by("population").len().sort("population"))
        out_df.write_csv(output[0], separator="\t")

## PYRHO

rule pyrho_make_table:
    input: json_smc=f"{out_path}/refpanel/smc/cluster-{{cluster}}_{config['name']}/model.final.json", samples=f"{out_path}/refpanel/smc/cluster-{{cluster}}_samples_{config['name']}.txt"
    output: f"{out_path}/refpanel/pyrho/cluster-{{cluster}}_{config['name']}_lookup-table.txt"
    params: mu=5e-9
    resources: threads=24
    run:
        set_df = pl.read_csv(input.samples, separator="\t", has_header=False)
        n = 2*set_df.height #haploid N
        N = int(n*1.3)
        smcpp_file = input.json_smc.replace(".json", ".csv")
        shell(f"pyrho make_table --samplesize {n} --approx --moran_pop_size {N} --numthreads {resources.threads} --mu {params.mu} --outfile {output} --smcpp_file {smcpp_file}")

rule pyrho_hyperparam:
    input: lookup=f"{out_path}/refpanel/pyrho/cluster-{{cluster}}_{config['name']}_lookup-table.txt", json_smc=f"{out_path}/refpanel/smc/cluster-{{cluster}}_{config['name']}/model.final.json", samples=f"{out_path}/refpanel/smc/cluster-{{cluster}}_samples_{config['name']}.txt"
    output: f"{out_path}/refpanel/pyrho/cluster-{{cluster}}_{config['name']}_hyperparam.txt"
    params: mu=5e-9
    resources: threads=6
    run:
        set_df = pl.read_csv(input.samples, separator="\t", has_header=False)
        n = 2*set_df.height
        N = int(n*1.3)
        smcpp_file = input.json_smc.replace(".json", ".csv")
        shell(f"pyrho hyperparam --samplesize {n} --tablefile {input.lookup} --mu {params.mu} --ploidy 2 --smcpp_file {smcpp_file} --outfile {output}")

rule pyrho_bcf:
    input: vcf = f"{out_path}/eagle/{{chrom}}_{config['name']}_highcov-notchimeric.phased.vcf.gz", samples = f"{out_path}/refpanel/smc/cluster-{{cluster}}_samples_{config['name']}.txt"
    output: temp(f"{out_path}/refpanel/pyrho/cluster-{{cluster}}_{config['name']}_{{chrom}}.bcf")
    run:
        shell("bcftools view -S {input.samples} {input.vcf} -Ob -o {output}")
        shell("tabix {output}")

rule pyrho_optimize:
    input: bcf = f"{out_path}/refpanel/pyrho/cluster-{{cluster}}_{config['name']}_{{chrom}}.bcf", lookup=f"{out_path}/refpanel/pyrho/cluster-{{cluster}}_{config['name']}_lookup-table.txt"
    output: f"{out_path}/refpanel/pyrho/cluster-{{cluster}}_{config['name']}_{{chrom}}_optimized.txt"
    resources: threads=6
    run:
        #hyper = pl.read_csv(input.hyperparam, separator="\t", has_header=True)
        #min_l2_row = hyper.sort("L2").head(1)
        #windowsize = str(min_l2_row["Window_Size"].item())
        #blockpenalty = str(min_l2_row["Block_Penalty"].item())
        windowsize = "50"
        blockpenalty = "50"
        shell("pyrho optimize --vcffile {input.bcf} --windowsize {windowsize} --blockpenalty {blockpenalty} --tablefile {input.lookup} --ploidy 2 --outfile {output} --numthreads {resources.threads} --logfile -") # ploidy 2 means unphased

## pyrho maps for moments
rule run_pyrho_crossovers_nb:
    output: f"{out_path}/refpanel/pyrho/cluster-0_{config['name']}_pyrho-estimates.tsv"
    run:
        file = tempfile.NamedTemporaryFile(suffix=".ipynb")
        shell(f"papermill scripts/compare_pyrho_crossovers.ipynb {file.name}")
        file.close()

rule split_pyrho_estimates:
    input: f"{out_path}/refpanel/pyrho/cluster-0_{config['name']}_pyrho-estimates.tsv"
    output: [f"{out_path}/refpanel/pyrho/bed/cluster-0_{chrom}.bed" for chrom in autosomal_chroms]
    run:
        df = (
            pl.read_csv(input[0], separator="\t", has_header=True,
                        columns=["chrom", "start", "end", "rate"])
            .select(["chrom", "start", "end", "rate"])
            .sort(["chrom", "start"])
        )
        for out_file in output:
            chrom = os.path.basename(out_file).replace("cluster-0_", "").replace(".bed", "")
            df.filter(pl.col("chrom") == chrom).write_csv(out_file, separator="\t", include_header=False)

rule pyrho_smoothed:
    input:
        pyrho=f"{out_path}/refpanel/pyrho/bed/cluster-0_{{chrom}}.bed",
        genome_size=path_to_chrom_sizes
    output: f"{out_path}/refpanel/pyrho/smoothed/cluster-0_{{chrom}}_smoothed-{{winsize}}.txt"
    run:
        tmp_bed_windows = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'tmp.bed')
        shell(f"bedtools makewindows -g {input.genome_size} -w {wildcards.winsize} | awk '$1==\"{wildcards.chrom}\"' > {tmp_bed_windows}")
        shell(f"bedtools map -a {tmp_bed_windows} -b {input.pyrho} -c 4 -o mean | awk '{{{{OFS=\"\\t\"; $4=($4==\".\"?0:$4); print}}}}' > {output[0]}")

rule pyrho_to_moments_map:
    input:
        pyrho=f"{out_path}/refpanel/pyrho/smoothed/cluster-0_{{chrom}}_smoothed-10000.txt",
        sizes=path_to_chrom_sizes
    output: f"{moments_dir}/rec_map/cluster-0_{{chrom}}.map"
    wildcard_constraints: win_size="[0-9]+"
    run:
        sizes = pl.read_csv(input.sizes, separator="\t", has_header=False,
                            new_columns=["chrom", "size"])
        chrom_end = sizes.filter(pl.col("chrom") == wildcards.chrom)["size"][0]
        df = pl.read_csv(input.pyrho, separator="\t", has_header=False,
                         new_columns=["chrom", "left_bound", "right_bound", "rate"], infer_schema_length=100_000)
        # cM per interval using Haldane's mapping function: -50 * ln(1 - 2r)
        df = df.with_columns(
            (pl.col("rate") * (pl.col("right_bound") - pl.col("left_bound"))).alias("r")
        )
        df = df.with_columns(
            (-50 * (1 - 2 * pl.col("r")).log(base=math.e)).clip(lower_bound=0.0).alias("cM_inc")
        )
        cum_cM = df["cM_inc"].cum_sum()
        left_cM = cum_cM.shift(1, fill_value=0.0)
        left_df = pl.DataFrame({"bp": df["left_bound"], "cM": left_cM})
        right_df = pl.DataFrame({"bp": df["right_bound"], "cM": cum_cM})
        map_df = (
            pl.concat([left_df, right_df])
            .unique(subset=["bp"])
            .sort("bp")
        )
        # Extend to start with rate=0 (cM stays at 0)
        if map_df["bp"][0] > 0:
            map_df = pl.concat([pl.DataFrame({"bp": [0], "cM": [0.0]}), map_df])
        # Extend to end with rate=0 (cM stays at last value)
        if map_df["bp"][-1] < chrom_end:
            map_df = pl.concat([map_df, pl.DataFrame({"bp": [chrom_end], "cM": [map_df["cM"][-1]]})])
        map_df.rename({"bp": "Pos", "cM": "Map(cM)"}).write_csv(output[0], separator="\t", include_header=True)

## ZARR stuff

rule convert_chr_to_zarr:
    input: vcf=f"{out_path}/eagle/{{chrom}}_{config['name']}_highcov-notchimeric.phased.vcf.gz", tbi = f"{out_path}/eagle/{{chrom}}_{config['name']}_highcov-notchimeric.phased.vcf.gz.tbi" 
    output: directory(f"{out_path}/refpanel/zarr/{{chrom}}_{config['name']}.zarr")
    run:
        exploded = os.path.splitext(output[0])[0] + ".exploded"
        json = os.path.splitext(output[0])[0] + ".json"
        shell(f"vcf2zarr explode --force {input.vcf} {exploded}")
        # had to remove hig bc it has a max of 4 alt alleles, whereas other fields had 11
        shell(f"vcf2zarr mkschema {exploded} | jq 'del(.fields[] | select((.name == \"call_PL\") or (.name == \"variant_HIG\") or (.name ==\"variant_IMPACT\"))) | del(.contigs[] | select(.id != \"{wildcards.chrom}\"))' > {json}")
        shell(f"vcf2zarr encode {exploded} {output} --schema {json}")
        shell(f"rm -r {exploded}")

rule create_acc_mask:
    input:  f"{out_path}/callable/gvcf/all_10.mappable.callable.bed"
    output: directory(f"{out_path}/refpanel/zarr/callable_{config['name']}.zarr/{{chrom}}")
    resources: threads=1
    run:
        output_path = output[0].replace(f"/{wildcards.chrom}", "")
        root = zarr.open(output_path, mode='a')
        file = tempfile.NamedTemporaryFile()
        note_out = file.name
        shell("papermill scripts/bed_to_accessibility.ipynb {note_out} -p path_chroms {path_to_chrom_sizes} -p chrom {wildcards.chrom} -p bed_path {input[0]} -p output_path {output_path}")
        file.close()


## Heterozygosity:

rule index_unfiltered_vcf:
    input: f"{out_path}/vcfs/{{chrom}}_{config['name']}.unfiltered.vcf.gz"
    output: f"{out_path}/vcfs/{{chrom}}_{config['name']}.unfiltered.vcf.gz.csi"
    run:
        shell("tabix -C {input}")   

rule compute_heterozygosity:
    input: f"{out_path}/vcfs/{{chrom}}_{config['name']}.unfiltered.vcf.gz", f"{out_path}/vcfs/{{chrom}}_{config['name']}.unfiltered.vcf.gz.csi"
    output: f"{out_path}/refpanel/het/{{chrom}}_{config['name']}.win-het.tsv", f"{out_path}/refpanel/het/{{chrom}}_{config['name']}.tot-het.tsv", f"{out_path}/refpanel/het/{{chrom}}_{config['name']}.bed"
    params: win_size = 100_000, step_size = 100_000
    resources: threads=4
    run:
        shell("python scripts/windowed_heterozygosity.py {input[0]} {output[0]} {output[1]} {output[2]} {wildcards.chrom} --num_cpus {resources.threads} --min_depth 5 --window_size {params.win_size} --step_size {params.step_size}")

rule accessibility_het_windows:
    input: callable=f"{out_path}/callable/gvcf/{{mcc_id}}_5.callable.bed", windows=f"{out_path}/refpanel/het/{{chrom}}_{config['name']}.bed"
    output: f"{out_path}/callable/het/{{chrom}}_{{mcc_id}}_5.callable.het.bed"
    run:
        shell("bedtools coverage -a {input.windows} -b {input.callable} > {output}")

checkpoint wait_for_vcf_samples:
    input: f"{out_path}/vcfs/samples_{config['name']}.tsv"
    output: touch(f"{out_path}/refpanel/het/checked_vcf_samples.touch")

def get_het_coverage_inputs(wildcards):
    checkpoints.wait_for_vcf_samples.get()
    df = pl.read_csv(f"{out_path}/vcfs/samples_{config['name']}.tsv", separator="\t", has_header=False)
    samples = df[df.columns[0]].to_list()
    samples = ["MCC01199" if sample == "MCC1199" else sample for sample in samples]
    #print(samples)
    return expand(f"{out_path}/callable/het/{{chrom}}_{{sample}}_5.callable.het.bed", chrom=autosomal_chroms, sample=samples)

rule compute_het_coverage:
    input: get_het_coverage_inputs
    output: touch(f"{out_path}/refpanel/het/computed_het_coverage.done")

## LD decay stuff

rule get_pop_list:
    input: unrelated_samples = f"{out_path}/refpanel/unrelated-samples_{config['name']}.txt", demo = "data/meta/recoded_demo.tsv"
    output: f"{out_path}/refpanel/ld/{{popu}}_samples_{config['name']}.list"
    run:
        if wildcards.popu == "all":
            shell(f"cp {input.unrelated_samples} {output}")
        else:
            unrelated_df = pl.read_csv(input.unrelated_samples, separator="\t", has_header=False, new_columns=["id"])
            demo_df = pl.read_csv(input.demo, separator="\t", has_header=True).select(["id","recoded_source"])
            unrelated_df = unrelated_df.join(demo_df, on="id", how="left")
            selected_df = unrelated_df.filter(pl.col("recoded_source").is_in([wildcards.popu]))
            print(selected_df)
            selected_df.select(["id"]).write_csv(output[0], separator="\t", include_header=False)


rule get_LD_decay:
    input: f"{out_path}/eagle/{{chrom}}_{config['name']}_highcov-notchimeric.phased.vcf.gz", f"{out_path}/refpanel/ld/{{popu}}_samples_{config['name']}.list"
    output: f"{out_path}/refpanel/ld/{{chrom}}_{{popu}}_ld-decay_{config['name']}.stat.gz"
    run:
        out_root = output[0].replace(".stat.gz", "")
        shell(f"PopLDdecay -InVCF {input[0]} -SubPop {input[1]} -OutStat {out_root}")

rule plot_LD_decay:
    input: [f"{out_path}/refpanel/ld/{{chrom}}_{pop}_ld-decay_{config['name']}.stat.gz" for pop in ld_pops]
    output: f"{out_path}/refpanel/ld/{{chrom}}_{config['name']}_ld-decay.pdf"
    run:
        tmp_file = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'tmp.list')
        out_root = output[0].replace(".pdf", "")
        fh = open(tmp_file, "w")
        for popfile, pop in zip(input, ld_pops):
            fh.write(f"/mnt/scratch/rodrigmu/marmoset-analyses{popfile}\t{pop}\n")
        fh.close()
        shell(f"perl ~/bin/Plot_OnePop.pl  -inList {tmp_file}  -output {out_root}")
        shell(f"rm {tmp_file}")

## Dadi stuff

rule get_popfile_for_dadi:
    input: unrelated_samples = f"{out_path}/refpanel/unrelated-samples_{config['name']}.txt", demo = "data/meta/recoded_demo.tsv"
    output: popfile = f"{out_path}/refpanel/dadi/{{pops}}_{config['name']}_popfile.txt", samplefile = f"{out_path}/refpanel/dadi/{{pops}}_{config['name']}_samples.txt"
    run:
        pop1,pop2 = wildcards.pops.split("--")
        unrelated_df = pl.read_csv(input.unrelated_samples, separator="\t", has_header=False, new_columns=["id"])
        demo_df = pl.read_csv(input.demo, separator="\t", has_header=True).select(["id","recoded_source"])
        unrelated_df = unrelated_df.join(demo_df, on="id", how="left")
        selected_df = unrelated_df.filter(pl.col("recoded_source").is_in([pop1, pop2])).select(["id", "recoded_source"])
        selected_df.write_csv(output.popfile, separator="\t", include_header=False)
        selected_df.select(["id"]).write_csv(output.samplefile, separator="\t", include_header=False)

rule subset_vcf_for_dadi:
    input: vcf = f"{out_path}/eagle/{{chrom}}_{config['name']}_highcov-notchimeric.phased.vcf.gz", samples = f"{out_path}/refpanel/dadi/{{pops}}_{config['name']}_samples.txt"
    output: temp(f"{out_path}/refpanel/dadi/{{chrom}}_{config['name']}_subset_{{pops}}.vcf.gz")
    wildcard_constraints: chrom = "chr[0-9XY]"
    run:
        tmp_vcf = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'tmp.vcf.gz')
        shell(f"bcftools view -S {input.samples} {input.vcf} -Oz -o {tmp_vcf}")
        #shell(f"bcftools +prune -m 0.2 -w 1000 {tmp_vcf} -Oz -o {output}")
        shell(f"mv {tmp_vcf} {output}")
        shell(f"tabix -p vcf {output}")
        shell(f"rm -f {tmp_vcf}")

rule concat_vcf_for_dadi:
    input: [f"{out_path}/refpanel/dadi/{chrom}_{config['name']}_subset_{{pops}}.vcf.gz" for chrom in autosomal_chroms[:1]]
    output: f"{out_path}/refpanel/dadi/all_{config['name']}_subset_{{pops}}.vcf.gz"
    run:
        shell(f"bcftools concat -Oz -o {output} {input}")
        shell(f"tabix -p vcf {output}")

rule get_sfs_dadi:
    input: popfile = f"{out_path}/refpanel/dadi/{{pops}}_{config['name']}_popfile.txt", vcf = f"{out_path}/refpanel/dadi/all_{config['name']}_subset_{{pops}}.vcf.gz"
    output: f"{out_path}/refpanel/dadi/all_{config['name']}_subset_{{pops}}.sfs"
    run:
        pop1,pop2 = wildcards.pops.split("--")
        df = pl.read_csv(input.popfile, separator="\t", has_header=False, new_columns=["id", "pop"])
        grouped_counts =df.group_by("pop").agg(pl.col("id").count().alias("n_samples"))
        proj1 = grouped_counts.filter(pl.col("pop") == pop1)["n_samples"].item()
        proj2 = grouped_counts.filter(pl.col("pop") == pop2)["n_samples"].item()
        proj_str = f"{proj1} {proj2}"
        shell(f"dadi-cli GenerateFs --vcf {input.vcf} --pop-info {input.popfile} --pop-ids {pop1} {pop2} --output {output} --projections {proj_str}")

rule run_dadi:
    input: f"{out_path}/refpanel/dadi/all_{config['name']}_subset_{{pops}}.sfs"
    output: f"{out_path}/refpanel/dadi/all_{config['name']}_subset_{{pops}}.no_mig.InferDM.opts.0"
    resources: threads=10   
    run:
        out_prefix = output[0].replace(".InferDM.opts.0", "")
        shell(f"dadi-cli InferDM --fs {input} --model no_mig --nomisid --lbounds 1e-3 1e-3 0 --ubounds 10 10 1 --output-prefix {out_prefix} --optimizations 400 --check-convergence 50 --cpus {resources.threads}")
        shell(f"dadi-cli BestFit --input-prefix {out_prefix}.InferDM --lbounds 1e-3 1e-3 0 --ubounds 10 10 1")

rule plot_dadi_sfs:
    input: data_fs = f"{out_path}/refpanel/dadi/all_{config['name']}_subset_{{pops}}.sfs", model = f"{out_path}/refpanel/dadi/all_{config['name']}_subset_{{pops}}.no_mig.InferDM.opts.0"
    output: f"{out_path}/refpanel/dadi/all_{config['name']}_subset_{{pops}}.no_mig.InferDM.pdf"
    run:
        model_path = input.model.replace("opts.0", "bestfits")
        shell(f"dadi-cli Plot --fs {input.data_fs} --demo-popt {model_path} --output {output[0]} --model no_mig")

## SIFT annotation
rule get_ungz_vcf:
    input: f"{out_path}/vcfs/{{chrom}}_{config['name']}.unfiltered.vcf.gz"
    output: temp(f"{out_path}/vcfs/{{chrom}}_{config['name']}.unfiltered.vcf")
    run:
        shell(f"bcftools view {input[0]} -Ov -o {output}")

rule annotate_with_sift:
    input: vcf = f"{out_path}/vcfs/{{chrom}}_{config['name']}.unfiltered.vcf"
    output: temp(f"{out_path}/refpanel/sift/{{chrom}}_{config['name']}.unfiltered.sift.vcf.gz")
    run:
        out_folder = "/".join(output[0].split("/")[:-1])
        out_fname = output[0].replace(".sift.vcf.gz", "_SIFTpredictions.vcf")
        shell(f"java -jar SIFT4G_Annotator.jar -c -i {input[0]} -d ./SIFT4G_Create_Genomic_DB/calJac4_sift/calJac4/ -r {out_folder}")
        shell(f"bcftools view -Oz -o {output[0]} {out_fname}")
        shell(f"tabix -p vcf {output[0]}")

rule get_annot_counts:
    input: vcf = f"{out_path}/refpanel/sift/{{chrom}}_{config['name']}.unfiltered.sift.vcf.gz"
    output: f"{out_path}/refpanel/sift/{{chrom}}_{config['name']}.unfiltered.sift.allele-counts_pred.tsv"
    run:
        out_root = output[0].replace("pred.tsv", "")
        shell(f"python scripts/count_alleles_by_annotation.py {input[0]} {out_root} {wildcards.chrom}")


## FST

rule get_fst_clusters:
    input:
        all_samples = f"{out_path}/vcfs/samples_{config['name']}.tsv",
        unrelated_samples = f"{out_path}/refpanel/unrelated-samples_{config['name']}.txt",
        demo = "data/meta/recoded_demo.tsv",
    output:
        clusters = f"{out_path}/refpanel/fst/unrelated_{config['name']}.clusters", samples_file = f"{out_path}/refpanel/fst/unrelated_{config['name']}.samples"
    run:
        vcf_samples = pl.read_csv(input.all_samples, separator="\t", has_header=False)["column_1"].to_list()
        unrelated_df = pl.read_csv(input.unrelated_samples, separator="\t", has_header=False, new_columns=["id"])
        unrelated_samples = unrelated_df["id"].to_list()
        demo = pl.read_csv(input.demo, separator="\t")
        demo = demo.filter(pl.col("id").is_in(unrelated_samples), pl.col("id").is_in(vcf_samples))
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
        bed=f"{out_path}/refpanel/plink/all_{config['name']}.bed",
        fam=f"{out_path}/refpanel/plink/all_{config['name']}.fam",
        bim=f"{out_path}/refpanel/plink/all_{config['name']}.bim",
        clusters=f"{out_path}/refpanel/fst/unrelated_{config['name']}.clusters",
        samples_file = f"{out_path}/refpanel/fst/unrelated_{config['name']}.samples"
    output:
        f"{out_path}/refpanel/fst/unrelated_{config['name']}.fst.summary"
    run:
        bed_root = os.path.splitext(input.bed)[0]
        out_root = os.path.splitext(os.path.splitext(output[0])[0])[0]
        shell(f"plink2 --threads 2 --memory 10000 --keep-fam {input.samples_file} --bfile {bed_root} --within {input.clusters} --fst CATPHENO method=hudson --out {out_root}")

# files for momentsLD analyses

def moments_chrom_sizes():
    # only getting the largest chroms since the smaller ones have too high rec rates
    return (
        pl.read_csv(path_to_chrom_sizes, separator="\t", new_columns=["chrom", "size"], has_header=False)
        .filter(pl.col("chrom").is_in(autosomal_chroms[:18]))
        .sort("chrom")
    )

rule get_moments_regions:
    input: chrom = path_to_chrom_sizes, acc_bed = f"{out_path}/callable/gvcf/high-cov_10.mappable.callable.bed"
    output: regions = f"{moments_dir}/regions/regions.bed"
    params: num_windows = lambda w: MOMENTS_WINDOWS[int(w.win_size)], min_cov = 0.7, seed = 42, distal_buffer = 10_000_000
    wildcard_constraints: win_size="[0-9]+"
    run:
        win_size = int(wildcards.win_size)
        step_size = win_size
        chrom_df = moments_chrom_sizes()
        tmp_dir = tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp")
        tmp_genome = os.path.join(tmp_dir, 'tmp.genome')
        tmp_core = os.path.join(tmp_dir, 'tmp.core.bed')
        tmp_windows = os.path.join(tmp_dir, 'tmp.windows.bed')
        # the callable bed is already in C collation, so it can be streamed as is and -g only has to list all of its chroms in that same order
        (
            pl.read_csv(input.chrom, separator="\t", new_columns=["chrom", "size"], has_header=False)
            .sort("chrom")
            .write_csv(tmp_genome, separator="\t", include_header=False)
        )
        # removing the distal buffer of each chromosome start/end
        core_df = chrom_df.with_columns(
            pl.lit(params.distal_buffer, dtype=pl.Int64).alias("start"),
            (pl.col("size") - params.distal_buffer).alias("end")
        ).filter(pl.col("end") - pl.col("start") >= win_size).select(["chrom", "start", "end"])
        core_df.write_csv(tmp_core, separator="\t", include_header=False)
        # making the windows, dropping the end of chrom wins that are not full size, then getting the coverage at each window and dropping the ones below min cov
        shell(
            "bedtools makewindows -b {tmp_core} -w {win_size} -s {step_size} | "
            "awk '$3 - $2 == {win_size}' | "
            "bedtools coverage -a stdin -b {input.acc_bed} -g {tmp_genome} -sorted | "
            "awk '$NF > {params.min_cov}' | cut -f1-3 > {tmp_windows}"
        )
        n_available = sum(1 for _ in open(tmp_windows))
        print(f"[get_moments_regions] win_size={win_size}: {n_available} windows pass min_cov={params.min_cov}; drawing {params.num_windows}", file=sys.stderr)
        if n_available < params.num_windows:
            raise ValueError(
                f"only {n_available} windows of {win_size} bp pass min_cov={params.min_cov}, but {params.num_windows} were requested; "
                f"lower MOMENTS_WINDOWS[{win_size}], min_cov ({params.min_cov}) or distal_buffer ({params.distal_buffer})"
            )
        # drawing the windows, sorted 
        shell("bedtools sample -i {tmp_windows} -n {params.num_windows} -seed {params.seed} | LC_ALL=C sort -k1,1 -k2,2n > {output.regions}")
        shutil.rmtree(tmp_dir)

rule split_moments_region:
    input: f"{moments_dir}/regions/regions.bed"
    output: f"{moments_dir}/regions/{{num}}.bed"
    wildcard_constraints: num="[0-9]+", win_size="[0-9]+"
    run:
        lines = open(input[0]).readlines()
        open(output[0], "w").write(lines[int(wildcards.num)])

rule get_moments_regions_cm:
    input:
        regions = f"{moments_dir}/regions/regions.bed",
        maps = [f"{moments_dir}/rec_map/cluster-0_{chrom}.map" for chrom in moments_chrom_sizes()["chrom"]]
    output:
        tsv = f"{moments_dir}/regions/regions_cM.tsv",
        pdf = f"{moments_dir}/regions/regions_cM.pdf"
    wildcard_constraints: win_size="[0-9]+"
    run:
        regions = pl.read_csv(input.regions, separator="\t", has_header=False, new_columns=["chrom", "start", "end"])
        per_chrom = []
        for map_file in input.maps:
            chrom = os.path.basename(map_file).replace("cluster-0_", "").replace(".map", "")
            sub = regions.filter(pl.col("chrom") == chrom)
            if sub.is_empty():
                continue
            rec_map = pl.read_csv(map_file, separator="\t", has_header=True).rename({"Pos": "bp", "Map(cM)": "cM"})
            # interpolating the cM values
            bounds = pl.concat([sub.select(pl.col("start").alias("bp")), sub.select(pl.col("end").alias("bp"))]).unique()
            # anti join because boundaries can land exactly on a map pos
            new_bounds = bounds.join(rec_map, on="bp", how="anti").with_columns(pl.lit(None, dtype=pl.Float64).alias("cM"))
            lookup = pl.concat([rec_map.select(["bp", "cM"]), new_bounds]).sort("bp").with_columns(pl.col("cM").interpolate_by("bp"))
            per_chrom.append(
                sub.join(lookup.rename({"bp": "start", "cM": "start_cM"}), on="start")
                   .join(lookup.rename({"bp": "end", "cM": "end_cM"}), on="end")
                   .with_columns((pl.col("end_cM") - pl.col("start_cM")).alias("cM"))
                   .select(["chrom", "start", "end", "cM"])
            )
        cm_df = pl.concat(per_chrom).sort(["chrom", "start"])
        cm = cm_df["cM"]
        stats = f"min {cm.min():.3f} | 25% {cm.quantile(0.25):.3f} | median {cm.median():.3f} | mean {cm.mean():.3f} | 75% {cm.quantile(0.75):.3f} | max {cm.max():.3f}"
        print(f"[get_moments_regions_cm] win_size={wildcards.win_size}: {cm_df.height} regions, cM {stats}", file=sys.stderr)
        cm_df.write_csv(output.tsv, separator="\t")
        chart = alt.Chart(cm_df).mark_bar().encode(
            x=alt.X("cM:Q", bin=alt.Bin(maxbins=40), title="Genetic length of region (cM)"),
            y=alt.Y("count()", title="Number of regions")
        )
        title = alt.TitleParams(
            text=f"{cm_df.height} regions of {int(wildcards.win_size) / 1e6:g} Mb",
            subtitle=f"cM: {stats}",
            anchor="start"
        )
        chart.properties(width=600, height=400, title=title).save(output.pdf)

rule get_moments_acc_mask:
    input: acc_bed=f"{out_path}/callable/gvcf/high-cov_10.mappable.callable.bed", region = f"{moments_dir}/regions/{{num}}.bed"
    output: f"{moments_dir}/acc_mask/{{num}}.bed"
    wildcard_constraints: num="[0-9]+", win_size="[0-9]+"
    run:
        shell("bedtools intersect -a {input.acc_bed} -b {input.region} > {output[0]}")

rule get_moments_popfile:
    input: meta = "data/meta/recoded_demo.tsv", unrelated_samples = f"{out_path}/refpanel/unrelated-samples_{config['name']}.txt"
    output: f"{moments_dir}/popfile/CIEA-NEPRC.pop"
    wildcard_constraints: win_size="[0-9]+"
    run:
        ID_COL = "recoded_source"
        selected_pops = ["CIEA","NEPRC"]
        meta_df = pl.read_csv(input.meta, separator="\t", has_header=True, infer_schema_length=10000).rename({"id": "sample_name"})
        samples = pl.read_csv(input.unrelated_samples, separator="\t", has_header=False, new_columns=["sample_name"])
        samples = samples.join(meta_df, on="sample_name", how="left")
        samples.filter(pl.col(ID_COL).is_in(selected_pops)).select("sample_name", ID_COL).write_csv(output[0], separator="\t", include_header=False)

rule concat_vcf_for_moments:
    input: [f"{out_path}/vcfs/{chrom}_{config['name']}_highcov-notchimeric.bcf" for chrom in autosomal_chroms]
    output:
        bcf = temp(f"{out_path}/vcfs/all_{config['name']}_highcov-notchimeric.tmp.bcf"),
        csi = temp(f"{out_path}/vcfs/all_{config['name']}_highcov-notchimeric.tmp.bcf.csi")
    resources: threads = 4
    run:
        shell("bcftools concat --threads {resources.threads} -Ob -o {output.bcf} {input}")
        shell("bcftools index --threads {resources.threads} -f {output.bcf}")

rule get_moments_vcf:
    input: vcf = f"{out_path}/vcfs/all_{config['name']}_highcov-notchimeric.tmp.bcf", vcf_idx = f"{out_path}/vcfs/all_{config['name']}_highcov-notchimeric.tmp.bcf.csi", samples = f"{moments_dir}/popfile/CIEA-NEPRC.pop", region = f"{moments_dir}/regions/{{num}}.bed", acc_region = f"{moments_dir}/acc_mask/{{num}}.bed"
    output: f"{moments_dir}/vcf/CIEA-NEPRC_{{num}}.vcf.gz"
    wildcard_constraints: num="[0-9]+", win_size="[0-9]+"
    resources: threads = 2
    run:
        tmp_dir = tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp")
        tmp_samples = os.path.join(tmp_dir, 'tmp.samples')
        shell("cut -f1 {input.samples} > {tmp_samples}")
        # Need to subset/trim first to then filter on the subsetted stream
        shell(
            "bcftools view --threads {resources.threads} -R {input.acc_region} -S {tmp_samples} -a -Ou {input.vcf} | "
            "bcftools view --threads {resources.threads} -m 2 -M 2 --min-ac 1 -e 'F_MISSING > 0.2' -Oz -o {output}"
        )
        shell("bcftools index -f {output}")

rule get_full_moments_vcf:
    input: vcf = f"{out_path}/vcfs/all_{config['name']}_highcov-notchimeric.tmp.bcf", vcf_idx = f"{out_path}/vcfs/all_{config['name']}_highcov-notchimeric.tmp.bcf.csi", samples = f"{moments_dir}/popfile/CIEA-NEPRC.pop"
    output: f"{moments_dir}/vcf/CIEA-NEPRC_all.vcf.gz"
    wildcard_constraints: win_size="[0-9]+"
    resources: threads = 2
    run:
        tmp_dir = tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp")
        tmp_samples = os.path.join(tmp_dir, 'tmp.samples')
        shell("cut -f1 {input.samples} > {tmp_samples}")
        shell(
            "bcftools view --threads {resources.threads} -S {tmp_samples} -a -Ou {input.vcf} | "
            "bcftools view --threads {resources.threads} -m 2 -M 2 --min-ac 1 -e 'F_MISSING > 0.2' -Oz -o {output}"
        )
        shell("bcftools index -f {output}")