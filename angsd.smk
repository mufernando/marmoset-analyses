import polars as pl
import re
import sys
import os
import altair as alt
import zarr
import itertools
import numpy as np
import uuid
import tempfile
import math
# Add scripts directory to path
sys.path.insert(1, './scripts')
from workflow_support import *


out_path = "output/angsd_newest/"

path_mcc_bcrams = "data/meta/samples_bcram_gvcf.tsv"
path_joanna_bcrams = "data/meta/joanna_bcrams.tsv"

path_mcc_samples = "output/refpanel/unrelated-samples_mcc-838-fixed.txt"
path_dp_mcc = "output/mosdepth/all_summary_mcc-838-fixed.tsv"
path_dp_joanna = "data/meta/joanna_mean_covs.tsv"

mcc_samples = pl.read_csv(path_mcc_samples, separator="\t", has_header=False)["column_1"].to_list()
#print(len(mcc_samples))

mcc_bcrams = pl.read_csv(path_mcc_bcrams, separator="\t").select("mcc_id", "bcram_path").rename({"mcc_id": "sample_id"}).filter(pl.col("sample_id").is_in(mcc_samples))
#print(mcc_bcrams.head())
assert len(mcc_bcrams) == len(mcc_samples), f"Number of bcrams does not match number of samples: {len(mcc_bcrams)} != {len(mcc_samples)}"
mcc_dp_df = pl.read_csv(path_dp_mcc, separator="\t", has_header=False).rename({"column_1":"chrom", "column_2":"chrom_size", "column_3":"covered_bases", "column_4":"overall_mean_depth", "column_5":"min", "column_6":"max", "column_7":"sample"}).filter(pl.col("chrom")=="total").select("sample", "overall_mean_depth").rename({"sample": "sample_id", "overall_mean_depth": "mean_depth"})
#print(mcc_dp_df.head())

mcc_bcrams = mcc_bcrams.join(mcc_dp_df, on="sample_id", how="left")
#print(mcc_bcrams.head())

joanna_bcrams = pl.read_csv(path_joanna_bcrams, separator="\t").with_columns(pl.col("Data File Url").str.replace("file://", "").alias("bcram_path")).select("Subject Id", "bcram_path").rename({"Subject Id": "sample_id"})
joanna_bcrams.head()
joanna_dp_df = pl.read_csv(path_dp_joanna, separator="\t").select("Readset", "Metric Value").rename({"Readset": "sample_id", "Metric Value": "mean_depth"})
#print(joanna_dp_df.head())

joanna_bcrams = joanna_bcrams.join(joanna_dp_df, on="sample_id", how="left")
#print(joanna_bcrams.head())

joanna_bcrams.describe()
mcc_bcrams.describe()
all_bcrams = pl.concat([mcc_bcrams, joanna_bcrams], how="diagonal")

samples = all_bcrams["sample_id"].to_list()
assert len(samples) == len(set(samples)), "There are duplicate sample IDs"

downsampled_cov = 4
downsample_fraction = np.minimum(np.round(downsampled_cov/all_bcrams["mean_depth"],2)*100, 100)
all_bcrams = all_bcrams.with_columns(downsample_fraction=np.array(downsample_fraction,dtype=int))
#print(all_bcrams.head())

chroms = ["chr1","chr2","chr3","chr4","chr5","chr6","chr7","chr8","chr9","chr10"]
ssets = ["all", "noA", "all_jac_sup", "NE_jac_sup", "joined_JP"]
Ks_per_sset = [[3,4,5,6], [3,4,5,6], [6], [4,5,6], [4,5,6]]

out_bamlist_with_meta = [f"{out_path}bam/bam_list_with_meta.txt"]

out_genolikes = [f"{out_path}{chrom}_genolike.beagle.gz" for chrom in chroms]

genolike_chroms = chroms + ["chr11", "chr12", "chr13", "chr14", "chr15", "chr16", "chr17", "chr18", "chr19", "chr20", "chr21", "chr22"]
out_genolikes_all = [f"{out_path}{chrom}_genolike.beagle.gz" for chrom in genolike_chroms]

# NGSadmix and pcangsd read the single joined beagle and use every autosome;
admix_chroms = genolike_chroms

out_bed = [f"{out_path}plink/{chrom}.bed" for chrom in chroms] + [f"{out_path}plink/joined/{sset}.bed" for sset in ssets]

out_fmix = [f"{out_path}fastmixture/{sset}.K{K}.s{s}.Q" for sset, Ks in zip(ssets, Ks_per_sset) for K in Ks for s in range(1, 11)]

out_fmix_pong = [f"{out_path}fastmixture/pong_outputs_{sset}" for sset in ssets]

out_pca = f"{out_path}pca/output.cov"

out_admix = [f"{out_path}admix/q_matrix_K-{K}_iter-{it}.qopt" for K in range(2, 6) for it in range(1, 11)]

out_pong = [f"{out_path}admix/pong_outputs"]

pops = ['G', 'P_MW', 'P_NE','J_SE', 'J_NE','CIEA', 'NEPRC' ]
out_saf = [f"{out_path}sfs/{chrom}_{popu}.saf.gz" for chrom in ["chr1"] for popu in pops]
out_2dsfs = [f"{out_path}sfs/{chrom}_pop1-{pair[0]}_pop2-{pair[1]}.2dsfs.ml" for chrom in ["chr1"] for pair in itertools.combinations(pops, 2)]
out_fst = [f"{out_path}fst/{chrom}_pop1-{pair[0]}_pop2-{pair[1]}.fst.idx" for chrom in ["chr1"] for pair in itertools.combinations(pops, 2)]

dstat_colonies = ["CIEA", "NEPRC", "NIH", "WNPRC", "SNPRC", "WNPRC-A", "UNO", "JHU", "NINDS", "WWP", "Utah"]
dstat_brasil = ["P_MW", "P_NE", "J_NE", "J_SE", "G"]
dstat_sets = {
    "all_out-A": dstat_colonies + dstat_brasil + ["A"],
    "all_out-G": dstat_colonies + dstat_brasil
}
dstat_chroms = chroms
dstat_block_size = 5_000_000

def n_dstat_trees(popset):
    n = len(dstat_sets[popset])
    return math.comb(n - 2, 2) * (n - 1)

out_dstat = [f"{out_path}dstat/{popset}.Observed.txt" for popset in dstat_sets]

rule all:
    input: out_genolikes_all, out_bamlist_with_meta, out_fmix, out_fmix_pong, out_pca, out_admix, out_pong, out_saf, out_2dsfs, out_fst, out_dstat

def get_bam_path(sample):
    return all_bcrams.filter(pl.col("sample_id")==sample)["bcram_path"][0]

def get_downsample_fraction(sample):
    return all_bcrams.filter(pl.col("sample_id")==sample)["downsample_fraction"][0]

def load_bam_pops(bam_list_path):
    bams = pl.read_csv(bam_list_path, separator=" ", has_header=False, new_columns=["bam_path"])
    bams = bams.with_columns(sample_id=pl.col("bam_path").str.replace(r".+bam\/(.+)\.cram", "${1}"))
    path_mcc_meta = "data/meta/recoded_demo.tsv"
    path_joanna_meta = "data/meta/joanna_metadata.tsv"
    mcc_demo = pl.read_csv(path_mcc_meta, separator="\t").select(["id", "recoded_source"]).rename({"id": "sample_id"})
    joanna_meta = pl.read_csv(path_joanna_meta, separator="\t")
    joanna_meta = joanna_meta.select("seq_id","spp_loc").rename({"seq_id":"sample_id", "spp_loc":"recoded_source"})
    meta = pl.concat([mcc_demo, joanna_meta], how="diagonal")
    return bams.join(meta, on="sample_id", how="left")

rule downsample_bcram:
    input: lambda wildcards: get_bam_path(wildcards.sample)
    output:
        f"{out_path}bam/{{sample}}.cram"
    run:
        downsample_fraction = get_downsample_fraction(wildcards.sample)
        seed = 12345
        if downsample_fraction > 99:
            shell(f"samtools view -T data/ref/calJac4.fa -C -o {output[0]} {input[0]}")
        else:
            shell(f"samtools view -T data/ref/calJac4.fa -s {seed}.{downsample_fraction} -C -o {output[0]} {input[0]}")

rule index_bcram:
    input:
        f"{out_path}bam/{{sample}}.cram"
    output:
        f"{out_path}bam/{{sample}}.cram.crai"
    run:
        shell(f"samtools index {input[0]} {output[0]}")

rule get_bam_list:
    input:
        bam_list = [f"{out_path}bam/{sample}.cram" for sample in samples],
        crai_list = [f"{out_path}bam/{sample}.cram.crai" for sample in samples]
    output: f"{out_path}bam/bam_list.txt"
    run:
        with open(output[0], "w") as f:
            for bam in input.bam_list:
                f.write(f"{bam}\n")

rule get_bam_list_with_meta:
    input:
        bam_list = f"{out_path}bam/bam_list.txt",
    output: f"{out_path}bam/bam_list_with_meta.txt"
    run:
        bams = pl.read_csv(input.bam_list, separator=" ", has_header=False, new_columns=["bam_path"])
        bams=bams.with_columns(sample_id=pl.col("bam_path").str.replace(r".+bam\/(.+)\.cram", "${1}"))
        path_mcc_meta = "data/meta/recoded_demo.tsv"
        path_joanna_meta = "data/meta/joanna_metadata.tsv"
        mcc_demo = pl.read_csv(path_mcc_meta, separator="\t").select(["id", "recoded_source"]).rename({"id": "sample_id"})
        joanna_meta = pl.read_csv(path_joanna_meta, separator="\t")
        joanna_meta =joanna_meta.select("seq_id","spp_loc").rename({"seq_id":"sample_id", "spp_loc":"recoded_source"})
        meta = pl.concat([mcc_demo, joanna_meta], how="diagonal")
        print(meta.head())
        bams = bams.join(meta, on="sample_id", how="left")
        bams.write_csv(output[0], separator="\t", include_header=True)

rule get_pruned_sites_list:
    input: "output/refpanel/plink/all_mcc-838-fixed.prune.in"
    output: f"{out_path}pruned_sites.txt"
    run:
        shell(f"sed 's/:/\t/; s/\\\\.*//' {input[0]} | awk '$1 ~ /^chr[1]$/' > {output[0]}")
        shell(f"angsd sites index {output[0]}")

rule get_naive_genocalls_from_lowcov:
    input: bam_list = f"{out_path}bam/bam_list.txt", sites = f"{out_path}pruned_sites.txt"
    output: f"{out_path}{{chrom}}_naive_genocalls.tped", f"{out_path}{{chrom}}_naive_genocalls.tfam"
    resources: threads=4
    wildcard_constraints: chrom=r"chr\d+"
    run:
        out_root = output[0].replace(".tped", "")
        tmp_chr_path = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'temp_{wildcards.chrom}.txt')
        shell(f"echo {wildcards.chrom} > {tmp_chr_path}")
        shell(f"angsd -b {input.bam_list} -ref data/ref/calJac4.fa -out {out_root} -GL 2 -doMajorMinor 1 -doGeno -4 -doPlink 2 -doPost 1 -postCutoff 0.95 -minMapQ 30 -minQ 20 -doMaf 1 -minMaf 0.02 -uniqueOnly -remove_bads 1 -only_proper_pairs 1 -minInd 60 -skipTriallelic 1 -nThreads {resources.threads} -rf {tmp_chr_path}")

rule compute_genoLikes:
    input: bam_list = f"{out_path}bam/bam_list.txt", sites = f"{out_path}pruned_sites.txt"
    # the .mafs.gz is declared so join_genoLikes can filter on MAF without re-reading the likelihoods
    output: f"{out_path}{{chrom}}_genolike.beagle.gz", f"{out_path}{{chrom}}_genolike.mafs.gz"
    resources: threads=4
    run:
        out_root = output[0].replace(".beagle.gz", "")
        tmp_chr_path = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'temp_{wildcards.chrom}.txt')
        shell(f"echo {wildcards.chrom} > {tmp_chr_path}")
        shell(f"angsd -b {input.bam_list} -ref data/ref/calJac4.fa -out {out_root} -doGlf 2 -GL 2 -doMajorMinor 1 -minMapQ 30 -minQ 20 -doMaf 1 -uniqueOnly -remove_bads 1 -only_proper_pairs 1 -minInd 60 -skipTriallelic 1 -nThreads {resources.threads} -rf {tmp_chr_path}")

rule tped_to_bed:
    input: f"{out_path}{{chrom}}_naive_genocalls.tped"
    output: f"{out_path}plink/{{chrom}}.bed"
    wildcard_constraints: chrom=r"chr\d+"
    run:
        input_root = input[0].replace(".tped", "")
        out_root = output[0].replace(".bed", "")
        shell("plink --threads 2 --memory 10000 --tfile {input_root} --make-bed --out {out_root}")

rule concat_chrom_plink:
    input:
        plink_beds=[f"{out_path}plink/{chrom}.bed" for chrom in chroms], keep_file = f"{out_path}keep-ids_{{sset}}.txt"
    output:
        bed=f"{out_path}plink/joined/{{sset}}.bed"
    run:
        tmp_filelist = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'filelist.txt')
        with open(tmp_filelist, 'w') as f:
            for bed in input.plink_beds:
                f.write(f"{bed.replace('.bed', '')}\n")
        plink_prefix_out = os.path.splitext(output["bed"])[0]
        shell(f"plink --memory 12000 --merge-list {tmp_filelist} --make-bed --keep-fam {input.keep_file} --maf 0.025 --out {plink_prefix_out}")

rule pop_map:
    input: f"{out_path}bam/bam_list.txt"
    output: f"{out_path}pop_map_{{sset}}.txt", f"{out_path}keep-ids_{{sset}}.txt", f"{out_path}bams_{{sset}}.txt", f"{out_path}ind2pop_{{sset}}.txt"
    run:
        bams = pl.read_csv(input[0], separator=" ", has_header=False, new_columns=["bam_path"])
        bams=bams.with_columns(sample_id=pl.col("bam_path").str.replace(r".+bam\/(.+)\.cram", "${1}"))
        path_mcc_meta = "data/meta/recoded_demo.tsv"
        path_joanna_meta = "data/meta/joanna_metadata.tsv"
        mcc_demo = pl.read_csv(path_mcc_meta, separator="\t").select(["id", "recoded_source"]).rename({"id": "sample_id"})
        joanna_meta = pl.read_csv(path_joanna_meta, separator="\t")
        joanna_meta =joanna_meta.select("seq_id","spp_loc").rename({"seq_id":"sample_id", "spp_loc":"recoded_source"})
        meta = pl.concat([mcc_demo, joanna_meta], how="diagonal")
        print(meta.head())
        bams = bams.join(meta, on="sample_id", how="left").with_columns(rn=pl.int_range(start=1, end=bams.height+1, dtype=pl.UInt32).alias("index"))
        if wildcards.sset == "all":
            outgroups = ["A","G","P_MW"]
        elif wildcards.sset == "noA":
            outgroups = ["G","P_MW"]
            bams = bams.filter(pl.col("recoded_source")!="A")
        elif wildcards.sset == "all_jac_sup":
            outgroups = ["A","G","P_MW","P_NE","J_NE", "J_SE"]
        elif wildcards.sset == "NE_jac_sup":
            outgroups = ["A","G","P_MW","J_NE"]
        elif wildcards.sset == "joined_JP":
            outgroups = ["G","P","J"]
            bams = bams.filter(pl.col("recoded_source")!="A")
            bams = bams.with_columns(recoded_source=pl.when(pl.col("recoded_source").is_in(["P_MW", "P_NE"])).then(pl.lit("P")).when(pl.col("recoded_source").is_in(["J_SE", "J_NE"])).then(pl.lit("J")).otherwise(pl.col("recoded_source")))
        else:
            raise ValueError(f"Unknown sset: {wildcards.sset}")
        bams.select("rn").write_csv(output[1], separator="\t", include_header=False)
        bams.select("bam_path").write_csv(output[2], separator="\t", include_header=False)
        pop_to_numeric = {pop: i+1 for i, pop in enumerate(outgroups)}
        pop_to_numeric["Other"] = 0
        bams.with_columns(pop_label = pl.when(pl.col("recoded_source").is_in(outgroups)).then(pl.col("recoded_source")).otherwise(pl.lit("Other"))).with_columns(pl.col("pop_label").replace(pop_to_numeric).alias("pop_numeric").cast(pl.Int32)).select("pop_numeric").write_csv(output[0], separator="\t", include_header=False)
        bams.select("recoded_source").write_csv(output[3], separator="\t", include_header=False)

rule fastmixture:
    input: bed = f"{out_path}plink/joined/{{sset}}.bed", pop_map = f"{out_path}pop_map_{{sset}}.txt"
    output: f"{out_path}fastmixture/{{sset}}.K{{K}}.s{{it}}.Q"
    resources: threads=2
    run:
        input_root = input.bed.replace(".bed", "")
        out_root = f"{out_path}fastmixture/{wildcards.sset}"
        shell(f"fastmixture --bfile {input_root} --K {wildcards.K} --threads {resources.threads} --seed {wildcards.it} --out {out_root} --supervised {input.pop_map}")

rule plot_fastmixture:
    input: Q_files = lambda wildcards: [f"{out_path}fastmixture/{wildcards.sset}.K{K}.s{s}.Q" for K in Ks_per_sset[ssets.index(wildcards.sset)] for s in range(1, 11)],
        bam_list = f"{out_path}bams_{{sset}}.txt",
        ind2pop = f"{out_path}ind2pop_{{sset}}.txt" 
    output: directory(f"{out_path}fastmixture/pong_outputs_{{sset}}")
    run:
        root_path = os.path.dirname(output[0])
        path_joanna_meta = "data/meta/joanna_metadata.tsv"
        path_mcc_meta = "data/meta/recoded_demo.tsv"
        mcc_demo = pl.read_csv(path_mcc_meta, separator="\t").select(["id", "recoded_source"])
        joanna_meta = pl.read_csv(path_joanna_meta, separator="\t")
        joanna_meta =joanna_meta.select("seq_id","spp_loc").rename({"seq_id":"id", "spp_loc":"recoded_source"})

        meta = pl.concat([mcc_demo, joanna_meta], how="diagonal")

        bam_paths = pl.read_csv(input.bam_list, separator="\t", has_header=False)["column_1"].to_list()
        sample_names = [path.split("/")[-1].split(".")[0] for path in bam_paths] # correct order of samples

        df = pl.DataFrame({"id": sample_names}).join(meta, on="id", how="left")

        # write ind2pop file
        random_string = str(uuid.uuid4().hex)
        popfile_path = f"{root_path}/ind2pop_{random_string}.txt"
        df.select("recoded_source").write_csv(popfile_path, separator="\t", include_header=False)
        shell(f"cp {input.ind2pop} {popfile_path}")
        # pop order
        #pop_order = ["A","G","P_MW","P_NE","J_SE","J_NE","CIEA","Utah","NIH","NINDS","JHU","UNO","WNPRC","WNPRC-A","WWP","UTAustin","CompanyA","CompanyB","SNPRC","NEPRC"]
        if (wildcards.sset == "noA"):
           pop_order = ["G","P_MW","P_NE","J_SE","NEPRC","NINDS","WNPRC","NIH","SNPRC","MIT","NEPRC_CompanyA","CompanyA","CompanyB","UTAustin","JHU","UNO","WNPRC-A","WWP","Utah","CIEA","J_NE"]
        elif wildcards.sset == "joined_JP":
            pop_order = ["G","P","J","NEPRC","NINDS","WNPRC","NIH","SNPRC","MIT","NEPRC_CompanyA","CompanyA","CompanyB","UTAustin","JHU","UNO","WNPRC-A","WWP","Utah","CIEA"]
        else:
            
             pop_order = ["A","G","P_MW","P_NE","J_SE","NEPRC","NINDS","WNPRC","NIH","SNPRC","MIT","NEPRC_CompanyA","CompanyA","CompanyB","UTAustin","JHU","UNO","WNPRC-A","WWP","Utah","CIEA","J_NE"]
        order_file =f"{root_path}/poporder_{random_string}.txt" 
        with open(order_file, "w") as f:
            for pop in pop_order:
                f.write(f"{pop}\n")

        # write file map
        Ks = []
        iters = []
        for Q_file in input.Q_files:
            K = Q_file.split(".K")[1].split(".s")[0]
            it = Q_file.split(".s")[1].split(".Q")[0]
            Ks.append(K)
            iters.append(it)
        file_map = pl.DataFrame({"ID": [f"K{K}_it{it}" for K, it in zip(Ks, iters)], "K": Ks, "path": [os.path.basename(f) for f in input.Q_files]})
        fmap_path = f"{root_path}/fmap_{random_string}.txt"
        file_map.write_csv(fmap_path, separator="\t", include_header=False)

        shell(f"pong -m {fmap_path} -i {popfile_path} -n {order_file} -o {output[0]} --disable_server")
        pong_sh_path = f"{output[0]}/pong.sh"
        with open(pong_sh_path, "w") as fh:
            print(f"pong -m {fmap_path} -i {popfile_path} -n {order_file} -o {output[0]}", file=fh)


rule get_pop_bam_list:
    input: bam_list = f"{out_path}bam/bam_list.txt"
    output: f"{out_path}bam/{{popu}}_list.txt", f"{out_path}bam/{{popu}}_list_with_meta.txt"
    run:
        bams = pl.read_csv(input.bam_list, separator=" ", has_header=False, new_columns=["bam_path"])
        bams=bams.with_columns(sample_id=pl.col("bam_path").str.replace(r".+bam\/(.+)\.cram", "${1}"))
        path_mcc_meta = "data/meta/recoded_demo.tsv"
        path_joanna_meta = "data/meta/joanna_metadata.tsv"
        mcc_demo = pl.read_csv(path_mcc_meta, separator="\t").select(["id", "recoded_source"]).rename({"id": "sample_id"})
        joanna_meta = pl.read_csv(path_joanna_meta, separator="\t")
        joanna_meta =joanna_meta.select("seq_id","spp_loc").rename({"seq_id":"sample_id", "spp_loc":"recoded_source"})
        meta = pl.concat([mcc_demo, joanna_meta], how="diagonal")
        print(meta.head())
        bams = bams.join(meta, on="sample_id", how="left")
        bams = bams.filter(pl.col("recoded_source")==wildcards.popu)
        bams.select("bam_path").write_csv(output[0], separator="\t", include_header=False)
        bams.write_csv(output[1], separator="\t", include_header=True)

rule compute_pop_saf:
    input: bam_list = f"{out_path}bam/{{popu}}_list.txt", sites = f"{out_path}pruned_sites.txt"
    output: f"{out_path}sfs/{{chrom}}_{{popu}}.saf.gz"
    resources: threads=2
    wildcard_constraints: chrom=r"chr\d+"
    run:
        out_root = output[0].replace(".saf.gz", "")
        tmp_chr_path = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'temp_{wildcards.chrom}.txt')
        shell(f"echo {wildcards.chrom} > {tmp_chr_path}")
        shell(f"angsd -b {input.bam_list} -anc data/ref/calJac4.fa -out {out_root} -GL 1 -doSaf 1 -rf {tmp_chr_path} -minMapQ 30 -minQ 15 -nThreads {resources.threads}")

rule compute_2dsfs:
    input: saf1 = f"{out_path}sfs/{{chrom}}_{{pop1}}.saf.gz", saf2 = f"{out_path}sfs/{{chrom}}_{{pop2}}.saf.gz"
    output: f"{out_path}sfs/{{chrom}}_pop1-{{pop1}}_pop2-{{pop2}}.2dsfs.ml"
    resources: threads=6
    wildcard_constraints: chrom=r"chr\d+"
    run:
        in1 = input.saf1.replace(".saf.gz", ".saf.idx")
        in2 = input.saf2.replace(".saf.gz", ".saf.idx")
        shell(f"realSFS {in1} {in2} -P {resources.threads} > {output[0]}")

rule pair_fst:
    input: saf1=f"{out_path}sfs/{{chrom}}_{{pop1}}.saf.gz", saf2=f"{out_path}sfs/{{chrom}}_{{pop2}}.saf.gz", sfs=f"{out_path}sfs/{{chrom}}_pop1-{{pop1}}_pop2-{{pop2}}.2dsfs.ml"
    output: fst_idx = f"{out_path}fst/{{chrom}}_pop1-{{pop1}}_pop2-{{pop2}}.fst.idx", fst_stats = f"{out_path}fst/{{chrom}}_pop1-{{pop1}}_pop2-{{pop2}}.fst.stats"
    resources: threads=1
    wildcard_constraints: chrom=r"chr\d+"
    run:
        root = output[0].replace(".fst.idx", "")
        saf1_idx = input.saf1.replace(".saf.gz", ".saf.idx")
        saf2_idx = input.saf2.replace(".saf.gz", ".saf.idx")
        shell(f"realSFS fst index {saf1_idx} {saf2_idx} -sfs {input.sfs} -fstout {root}")
        shell(f"realSFS fst stats {output.fst_idx} > {output.fst_stats}")

rule join_genoLikes:
    input:
        beagles = [f"{out_path}{chrom}_genolike.beagle.gz" for chrom in admix_chroms],
        mafs = [f"{out_path}{chrom}_genolike.mafs.gz" for chrom in admix_chroms]
    output: f"{out_path}genolike.beagle.gz"
    params: min_maf = 0.01, thin_proportion = 0.1, jobs = 11
    resources: threads=22
    run:
        beagles_str = " ".join(input.beagles)
        mafs_str = " ".join(input.mafs)
        shell(f"python scripts/process_beagle.py --min_maf {params.min_maf} --mafs_files {mafs_str} "
              f"--thin_proportion {params.thin_proportion} --jobs {params.jobs} --threads {resources.threads} "
              f"--verbose {output[0]} {beagles_str}")

rule run_ngsadmix:
    input: genolike = f"{out_path}genolike.beagle.gz"
    output: f"{out_path}admix/q_matrix_K-{{K}}_iter-{{it}}.qopt"
    threads: 4
    params: min_maf = 0.01, tol_like50 = 2.0, maxiter = 10000
    run:
        out_root = output[0].replace(".qopt", "")
        shell(f"NGSadmix -likes {input.genolike} -K {wildcards.K} -P {threads} -s {wildcards.it} "
              f"-minMaf {params.min_maf} -tolLike50 {params.tol_like50} -maxiter {params.maxiter} -o {out_root}")


rule plot_admixture:
    input: Q_files = out_admix, bam_list = f"{out_path}bam/bam_list.txt",
    output: directory(f"{out_path}admix/pong_outputs")
    run:
        root_path = os.path.dirname(output[0])
        path_joanna_meta = "data/meta/joanna_metadata.tsv"
        path_mcc_meta = "data/meta/recoded_demo.tsv"
        mcc_demo = pl.read_csv(path_mcc_meta, separator="\t").select(["id", "recoded_source"])
        joanna_meta = pl.read_csv(path_joanna_meta, separator="\t")
        joanna_meta =joanna_meta.select("seq_id","spp_loc").rename({"seq_id":"id", "spp_loc":"recoded_source"})

        meta = pl.concat([mcc_demo, joanna_meta], how="diagonal")

        bam_paths = pl.read_csv(input.bam_list, separator="\t", has_header=False)["column_1"].to_list()
        sample_names = [path.split("/")[-1].split(".")[0] for path in bam_paths] # correct order of samples

        df = pl.DataFrame({"id": sample_names}).join(meta, on="id", how="left")

        # write ind2pop file
        random_string = str(uuid.uuid4().hex)
        popfile_path = f"{root_path}/ind2pop_{random_string}.txt"
        df.select("recoded_source").write_csv(popfile_path, separator="\t", include_header=False)
        
        # pop order
        #pop_order = ["A","G","P_MW","P_NE","J_SE","J_NE","CIEA","Utah","NIH","NINDS","JHU","UNO","WNPRC","WNPRC-A","WWP","UTAustin","CompanyA","CompanyB","SNPRC","NEPRC"]
        pop_order = ["A","G","P_MW","P_NE","J_SE","NEPRC","NINDS","WNPRC","NIH","SNPRC","MIT","NEPRC_CompanyA","CompanyA","CompanyB","UTAustin","JHU","UNO","WNPRC-A","WWP","Utah","CIEA","J_NE"]
        order_file =f"{root_path}/poporder_{random_string}.txt" 
        with open(order_file, "w") as f:
            for pop in pop_order:
                f.write(f"{pop}\n")

        # write file map, best-likelihood run first within each K.
        runs = []
        for Q_file in input.Q_files:
            K = Q_file.split("K-")[1].split("_iter-")[0]
            it = Q_file.split("iter-")[1].split(".qopt")[0]
            log_file = Q_file.replace(".qopt", ".log")
            loglike = None
            n_iter = None
            try:
                with open(log_file) as fh:
                    log_text = fh.read()
                m = re.search(r"best like=(-?[\d.]+)", log_text)
                if m:
                    loglike = float(m.group(1))
                m = re.search(r"after (\d+) iterations", log_text)
                if m:
                    n_iter = int(m.group(1))
            except FileNotFoundError:
                pass
            runs.append({"K": K, "iter": it, "path": Q_file, "loglike": loglike, "n_iter": n_iter})
        # unparseable logs sort last within their K rather than silently leading it
        runs.sort(key=lambda r: (int(r["K"]), -(r["loglike"] if r["loglike"] is not None else float("-inf"))))
        missing = [r for r in runs if r["loglike"] is None]
        if missing:
            print(f"WARNING: no 'best like=' found for {len(missing)} run(s); they are ordered last within their K.")

        file_map = pl.DataFrame({
            "ID": [f"K{r['K']}_it{r['iter']}" for r in runs],
            "K": [r["K"] for r in runs],
            "path": [os.path.basename(r["path"]) for r in runs],
        })
        fmap_path = f"{root_path}/fmap_{random_string}.txt"
        file_map.write_csv(fmap_path, separator="\t", include_header=False)

        shell(f"pong -m {fmap_path} -i {popfile_path} -n {order_file} -o {output[0]} --disable_server")
        pong_sh_path = f"{output[0]}/pong.sh"
        with open(pong_sh_path, "w") as fh:
            print(f"pong -m {fmap_path} -i {popfile_path} -n {order_file} -o {output[0]}", file=fh)
        # ordering by lik
        lik_rows = []
        for r in runs:
            best_for_K = max((x["loglike"] for x in runs
                              if x["K"] == r["K"] and x["loglike"] is not None), default=None)
            lik_rows.append({
                "ID": f"K{r['K']}_it{r['iter']}",
                "K": int(r["K"]),
                "seed": int(r["iter"]),
                "loglike": r["loglike"],
                "delta_from_best_K": (best_for_K - r["loglike"])
                                     if (best_for_K is not None and r["loglike"] is not None) else None,
                "n_iter": r["n_iter"],
                "qopt": os.path.basename(r["path"]),
            })
        pl.DataFrame(lik_rows).write_csv(f"{output[0]}/run_likelihoods.tsv", separator="\t")


rule run_pca_angsd:
    input: genolike = f"{out_path}genolike.beagle.gz"
    output: f"{out_path}pca/output.cov"
    resources: threads=2
    params: eig = 15, maf=0.02
    run:
        out_root = output[0].replace(".cov", "")
        shell(f"pcangsd -b {input.genolike} -o {out_root} -t {resources.threads} --maf {params.maf} --eig {params.eig}")

rule dstat_pop_files:
    input: bam_list = f"{out_path}bam/bam_list.txt"
    output:
        bams = f"{out_path}dstat/{{popset}}.bams.txt",
        popsize = f"{out_path}dstat/{{popset}}.size",
        names = f"{out_path}dstat/{{popset}}.name"
    wildcard_constraints: popset="|".join(dstat_sets)
    run:
        bams = load_bam_pops(input.bam_list)
        set_pops = dstat_sets[wildcards.popset]
        # bams have to be grouped by population in the order of the set, to line up with the
        # size file; the outgroup is last because angsd is run with -useLast 1
        groups = [bams.filter(pl.col("recoded_source")==popu).sort("sample_id") for popu in set_pops]
        for popu, group in zip(set_pops, groups):
            assert group.height > 0, f"No bams for population {popu} in {wildcards.popset}"
        pl.concat(groups).select("bam_path").write_csv(output.bams, separator="\t", include_header=False)
        with open(output.popsize, "w") as f:
            for group in groups:
                f.write(f"{group.height}\n")
        with open(output.names, "w") as f:
            for popu in set_pops:
                f.write(f"{popu}\n")

rule dstat_chrom:
    input:
        bams = f"{out_path}dstat/{{popset}}.bams.txt",
        popsize = f"{out_path}dstat/{{popset}}.size"
    output: f"{out_path}dstat/chroms/{{popset}}.{{chrom}}.abbababa2"
    resources: threads=4
    wildcard_constraints: popset="|".join(dstat_sets), chrom=r"chr\d+"
    run:
        out_root = output[0].replace(".abbababa2", "")
        shell(f"angsd -doAbbababa2 1 -doCounts 1 -bam {input.bams} -sizeFile {input.popsize} -useLast 1 "
              f"-ref data/ref/calJac4.fa -out {out_root} -r {wildcards.chrom} -blockSize {dstat_block_size} "
              f"-minMapQ 30 -minQ 20 -uniqueOnly 1 -remove_bads 1 -only_proper_pairs 1 -p {resources.threads}")

rule dstat_concat:
    input: lambda wildcards: [f"{out_path}dstat/chroms/{wildcards.popset}.{chrom}.abbababa2" for chrom in dstat_chroms]
    output: f"{out_path}dstat/{{popset}}.abbababa2"
    wildcard_constraints: popset="|".join(dstat_sets)
    run:
        # common header, then every block of every chromosome
        shell(f"head -n 1 {input[0]} > {output[0]}")
        for chrom_file in input:
            shell(f"tail -n +2 {chrom_file} >> {output[0]}")
        n_trees = n_dstat_trees(wildcards.popset)
        with open(output[0]) as f:
            n_rows = sum(1 for _ in f) - 1
        assert n_rows % n_trees == 0, f"{output[0]}: {n_rows} rows not a multiple of {n_trees} trees"

rule dstat_dstat:
    input:
        abba = f"{out_path}dstat/{{popset}}.abbababa2",
        popsize = f"{out_path}dstat/{{popset}}.size",
        names = f"{out_path}dstat/{{popset}}.name"
    output:
        observed = f"{out_path}dstat/{{popset}}.Observed.txt",
        transrem = f"{out_path}dstat/{{popset}}.TransRem.txt"
    wildcard_constraints: popset="|".join(dstat_sets)
    run:
        angsd_root = input.abba.replace(".abbababa2", "")
        out_root = output.observed.replace(".Observed.txt", "")
        shell(f"Rscript scripts/estAvgError.R angsdFile={angsd_root} out={out_root} "
              f"sizeFile={input.popsize} nameFile={input.names}")
