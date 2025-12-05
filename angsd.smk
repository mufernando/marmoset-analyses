import polars as pl
import sys
import os
import altair as alt
import zarr
import itertools
import numpy as np
# Add scripts directory to path
sys.path.insert(1, './scripts')
from workflow_support import *


# Essential paths
out_path = "output/angsd"
path_metadata = f"{out_path}/meta/metadata.tsv"
path_full_metadata = "data/meta/recoded_demo.tsv"
path_bcram_df = "data/meta/bcram_paths_mcc-and-joanna.tsv"
path_dp_df = "output/mosdepth/all_summary_mcc-838-fixed.tsv"

fullmeta = pl.read_csv(path_full_metadata, separator="\t")
add = pl.DataFrame({"id": ["NEX1-10", "NEX1-13", "NEX1-14", "NEX1-15", "NEX1-16", "NEX1-19", "NEX1-20", "Baguette", "Maisie"], "recoded_source": ["Cpenicillata-DF", "Cjacchus-NE", "Cjacchus-NE", "Cjacchus-NE", "Cjacchus-NE", "Cjacchus-SE", "Cjacchus-SE", "priT2T", "secT2T"]})
add = add.with_columns(colony=pl.col("recoded_source"))
meta = pl.concat([fullmeta, add], how="diagonal")
if not os.path.exists(path_metadata):
    os.makedirs(os.path.dirname(path_metadata), exist_ok=True)
    meta.write_csv(path_metadata, separator="\t")


bcram_df = pl.read_csv(path_bcram_df, separator="\t")
bcram_df = bcram_df.with_columns(pl.col("Subject Id").str.replace("_","-").alias("sample"), pl.col("Data File Url").str.replace("file://", "").alias("bcram_path"))
dp_df = pl.read_csv(path_dp_df, separator="\t", has_header=False).rename({"column_1":"chrom", "column_2":"chrom_size", "column_3":"covered_bases", "column_4":"overall_mean_depth", "column_5":"min", "column_6":"max", "column_7":"sample"}).filter(pl.col("chrom")=="total")
dp_df
bcram_df = bcram_df.select("sample", "bcram_path").join(dp_df.select("overall_mean_depth", "sample"), on="sample", how="left").fill_null(2)
downsample_fraction = np.minimum(np.round(5/bcram_df["overall_mean_depth"],2)*100, 100)
bcram_df = bcram_df.with_columns(downsample_fraction=np.array(downsample_fraction,dtype=int))

samples = bcram_df["sample"].to_list()

out_pca = f"output/angsd/pca/output.cov"


rule all:
    input: out_pca

def get_bam_path(sample):
    return bcram_df.filter(pl.col("sample")==sample)["bcram_path"][0]

def get_downsample_fraction(sample):
    return bcram_df.filter(pl.col("sample")==sample)["downsample_fraction"][0]

rule downsample_bcram:
    input: lambda wildcards: get_bam_path(wildcards.sample)
    output:
        "output/angsd/bam/{sample}.cram"
    run:
        downsample_fraction = get_downsample_fraction(wildcards.sample)
        seed = 12345
        if downsample_fraction > 99:
            shell(f"samtools view -T data/ref/calJac4.fa -C -o {output[0]} {input[0]}")
        else:
            shell(f"samtools view -T data/ref/calJac4.fa -s {seed}.{downsample_fraction} -C -o {output[0]} {input[0]}")

rule index_bcram:
    input:
        "output/angsd/bam/{sample}.cram"
    output:
        "output/angsd/bam/{sample}.cram.crai"
    run:
        shell(f"samtools index {input[0]} {output[0]}")

rule get_bam_list:
    input:
        bam_list = [f"output/angsd/bam/{sample}.cram" for sample in samples],
        crai_list = [f"output/angsd/bam/{sample}.cram.crai" for sample in samples]
    output: f"output/angsd/bam/bam_list.txt"
    run:
        with open(output[0], "w") as f:
            for bam in input.bam_list:
                f.write(f"{bam}\n")

rule get_pruned_sites_list:
    input: "output/refpanel/plink/all_mcc-838-fixed.prune.in"
    output: "output/angsd/pruned_sites.txt"
    run:
        shell(f"sed 's/:/\t/; s/\\\\.*//' {input[0]} | awk '$1 ~ /^chr[12]$/' > {output[0]}")
        shell(f"angsd sites index {output[0]}")

rule compute_genoLikes:
    input: bam_list = f"output/angsd/bam/bam_list.txt", sites = "output/angsd/pruned_sites.txt"
    output: f"output/angsd/genolike.beagle.gz"
    resources: threads=5
    run:
        out_root = output[0].replace(".beagle.gz", "")
        tmp_chr = os.path.join(os.path.dirname(output[0]), "tmp_chr.txt")
        shell(f"cut -f1 {input.sites} | sort | uniq > {tmp_chr}")
        shell(f"angsd -b {input.bam_list} -ref data/ref/calJac4.fa -out {out_root} -doGlf 2 -GL 2 -doMajorMinor 1 -minMapQ 30 -minQ 20 -doMaf -uniqueOnly -remove_bads 1 -only_proper_pairs 1 -minInd 70 -skipTriallelic 1 -nThreads {resources.threads} -sites {input.sites} -rf {tmp_chr}")

rule run_pca_angsd:
    input: genolike = f"output/angsd/genolike.beagle.gz"
    output: f"output/angsd/pca/output.cov"
    resources: threads=8
    run:
        out_root = output[0].replace(".cov", "")
        shell(f"pcangsd -b {input.genolike} -o {out_root} -t {resources.threads} --maf 0.05 --eig 30")