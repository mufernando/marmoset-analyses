# original vcf: all samples
import polars as pl
import zarr
import os
import tempfile

# Config
configfile: "config/mcc_838_fixed.yaml"

# Essential paths
out_path = "output"
path_to_chrom_sizes = "data/ref/calJac4.chrom.sizes"
path_high_coverage_samples = f"output/mosdepth/high_coverage_samples_{config['name']}.txt"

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

# Define MERGED VCFs outputs
merged_out = [f"{out_path}/mergedpanel/{chrom}_{config['name']}_merged.vcf.gz" for chrom in autosomal_chroms]

# Define IBIS output
ibis_out = [f"{out_path}/mergedpanel/ibis/kinship_coefficients_{config['name']}.coef"]
ibis_ped_out = [f"{out_path}/mergedpanel/ibis/compare_ibis_ped_{config['name']}.ipynb"]

# Define KING output
king_out = [f"{out_path}/mergedpanel/king/all_{config['name']}.kin0"]

# Define PCA output
pca_out = [f"{out_path}/mergedpanel/pca/all_{config['name']}.eigenval", f"{out_path}/mergedpanel/pca/unrelated_{config['name']}.eigenval"]
pca_plots_out = [f"{out_path}/mergedpanel/pca/{sset}_{config['name']}.ipynb" for sset in ["all", "unrelated"]]

# Define HAPLONET output
haplonet_out = [f"{out_path}/mergedpanel/haplonet/pca_{config['name']}.eigenvec"] + [f"{out_path}/mergedpanel/haplonet/admix_{config['name']}.k{k}.q" for k in [2, 3, 4, 5, 6]]
haplonet_pca_plot = [f"{out_path}/mergedpanel/haplonet/pca_{config['name']}.ipynb"]

# Define FST output
fst_out = [f"{out_path}/mergedpanel/fst/{sset}_{config['name']}.fst.summary" for sset in ["all", "unrelated"]]

# Define GARLIC output
garlic_out = [f"{out_path}/mergedpanel/garlic/all_{config['name']}.roh.tsv"]

zarr_out = [f"{out_path}/mergedpanel/zarr/{chrom}_{config['name']}.zarr" for chrom in autosomal_chroms]
kuhli_acc_mask = [f"{out_path}/mergedpanel/zarr/kuhli_callable_{config['name']}.zarr/{chrom}" for chrom in autosomal_chroms[:10]]

out_allel = [f"{out_path}/mergedpanel/allel/{chrom}_{config['name']}.ipynb" for chrom in autosomal_chroms]
out_bedgraph = [f"{out_path}/tracks/{chrom}_cluster0_pi.bedGraph" for chrom in autosomal_chroms]

# Define high-impact mutation carrier output
high_impact_tsv = "data/meta/high_impact_mutations.tsv"
high_impact_out = [f"{out_path}/high_impact/{t}_{config['name']}.tsv" for t in ["variants", "high_impact_mutations_filters"]]

rule all:
    input: merged_out, ibis_out, king_out, pca_out, pca_plots_out, garlic_out, ibis_ped_out, fst_out, zarr_out, kuhli_acc_mask, out_allel, out_bedgraph, high_impact_out #haplonet_out, haplonet_pca_plot


## Indexing B/VCFs

rule index_bcf:
    input: "{prefix}.bcf"
    output: "{prefix}.bcf.csi"
    run:
        shell(f"bcftools index -f {input}")

rule index_vcf:
    input: "{prefix}.vcf.gz"
    output: "{prefix}.vcf.gz.csi"
    run:
        shell(f"bcftools index -f {input}")



## Getting sample lists

rule get_all_samples:
    input: f"{out_path}/vcfs/chr20_{config['name']}.unfiltered.vcf.gz"
    output: f"{out_path}/ssets/all_samples_{config['name']}.txt"
    run:
        shell(f"bcftools query -l {input} > {output}")

rule get_trio_samples:
    input: f"{out_path}/ssets/all_samples_{config['name']}.txt"
    output: f"{out_path}/ssets/trio_samples_{config['name']}.txt"
    run:
        vcf_samples = set(pl.read_csv(input[0], separator="\t", has_header=False)["column_1"].to_list())
        demo = pl.read_csv("data/meta/recoded_demo.tsv", separator="\t")
        trio_samples = set(demo.filter(pl.col("recoded_source").is_in(["calJac"]))["id"].to_list())
        trio_vcf_samples = list(vcf_samples.intersection(trio_samples))
        df = pl.DataFrame({"column_1": trio_vcf_samples})
        df.write_csv(output[0], separator="\t", include_header=False)

rule get_sister_species_samples:
    input: f"{out_path}/ssets/all_samples_{config['name']}.txt"
    output: f"{out_path}/ssets/sister-species_samples_{config['name']}.txt"
    run:
        vcf_samples = set(pl.read_csv(input[0], separator="\t", has_header=False)["column_1"].to_list())
        demo = pl.read_csv("data/meta/recoded_demo.tsv", separator="\t")
        sister_species_samples = set(demo.filter(pl.col("recoded_source").is_in(["calKuh","calGeo"]))["id"].to_list())
        sister_species_vcf_samples = list(vcf_samples.intersection(sister_species_samples))
        df = pl.DataFrame({"column_1": sister_species_vcf_samples})
        df.write_csv(output[0], separator="\t", include_header=False)

rule get_chimeric_highcov_samples:
    input: f"{out_path}/mosdepth/high_coverage_samples_{config['name']}.txt", f"{out_path}/ssets/highcov_notchimeric_samples_{config['name']}.txt"
    output: f"{out_path}/ssets/chimeric_highcov_samples_{config['name']}.txt"
    run:
        highcov_samples = set(pl.read_csv(input[0], separator="\t", has_header=False)["column_1"].to_list())
        highcov_notchimeric_samples = set(pl.read_csv(input[1], separator="\t", has_header=False)["column_1"].to_list())
        chimeric_highcov_samples = highcov_samples.difference(highcov_notchimeric_samples).difference(set(["SAMN03275523", "SAMN03275522"]))
        df = pl.DataFrame({"column_1": list(chimeric_highcov_samples)})
        df.write_csv(output[0], separator="\t", include_header=False)


## SNPs in reference panel

rule get_snps_in_ref_panel:
    input: f"{out_path}/eagle/{{chrom}}_{config['name']}_highcov-notchimeric.phased.vcf.gz"
    output: f"{out_path}/mergedpanel/{{chrom}}_{config['name']}_snps_in_ref_panel.bed.gz"
    run:
        shell(f"bcftools query -f '%CHROM\t%POS0\t%POS\n' {input} | bgzip -c > {output}")
        shell(f"tabix -p bed {output}")

## Getting the separate VCFs

rule get_trio_vcf:
    input: f"{out_path}/vcfs/{{chrom}}_{config['name']}.unfiltered.vcf.gz", f"{out_path}/ssets/trio_samples_{config['name']}.txt", f"{out_path}/mergedpanel/{{chrom}}_{config['name']}_snps_in_ref_panel.bed.gz", f"{out_path}/vcfs/{{chrom}}_{config['name']}.unfiltered.vcf.gz.csi" #original vcf, SAMPLES file, snps in ref panel
    output: f"{out_path}/vcfs/{{chrom}}_{config['name']}_trio.bcf" #trio vcf
    run:
        shell(f"bcftools view -S {input[1]} -R {input[2]} --types snps -m 2 -M 2 -Ob -o {output} {input[0]} ")

rule get_sister_species_vcf:
    input: f"{out_path}/vcfs/{{chrom}}_{config['name']}.unfiltered.vcf.gz", f"{out_path}/ssets/sister-species_samples_{config['name']}.txt", f"{out_path}/mergedpanel/{{chrom}}_{config['name']}_snps_in_ref_panel.bed.gz" #original vcf, SAMPLES file, snps in ref panel
    output: f"{out_path}/vcfs/{{chrom}}_{config['name']}_sister-species.bcf" #sister species vcf
    run:
        shell(f"bcftools view -S {input[1]} -R {input[2]} --types snps -m 2 -M 2 -Ob -o {output} {input[0]}")
        shell(f"bcftools index -f {output[0]}")


rule get_chimeric_highcov_vcf:
    input: f"{out_path}/vcfs/{{chrom}}_{config['name']}.unfiltered.vcf.gz", f"{out_path}/ssets/chimeric_highcov_samples_{config['name']}.txt", f"{out_path}/mergedpanel/{{chrom}}_{config['name']}_snps_in_ref_panel.bed.gz", f"{out_path}/vcfs/{{chrom}}_{config['name']}.unfiltered.vcf.gz.csi" #original vcf, SAMPLES file, snps in ref panel
    output: f"{out_path}/vcfs/{{chrom}}_{config['name']}_chimeric-highcov.bcf" #chimeric vcf
    run:
        shell(f"bcftools view -S {input[1]} -R {input[2]} --types snps -m 2 -M 2 -Ob -o {output} {input[0]}")

## Merging VCFs

rule get_merged_biallelic_vcf:
    input: 
        ref_panel_snps = f"{out_path}/mergedpanel/{{chrom}}_{config['name']}_snps_in_ref_panel.bed.gz",
        ref_panel_vcf = f"{out_path}/eagle/{{chrom}}_{config['name']}_highcov-notchimeric.phased.vcf.gz", 
        trio_vcf = f"{out_path}/vcfs/{{chrom}}_{config['name']}_trio.bcf", 
        #sister_species_vcf = f"{out_path}/vcfs/{{chrom}}_{config['name']}_sister-species.bcf", 
        chimeric_highcov_vcf = f"{out_path}/vcfs/{{chrom}}_{config['name']}_chimeric-highcov.bcf", 
        glimpse_imputed_vcf = f"{out_path}/glimpse/{{chrom}}_{config['name']}.imputed.vcf.gz", 
        ref_panel_csi = f"{out_path}/eagle/{{chrom}}_{config['name']}_highcov-notchimeric.phased.vcf.gz.csi", 
        trio_csi = f"{out_path}/vcfs/{{chrom}}_{config['name']}_trio.bcf.csi", 
        #sister_species_csi = f"{out_path}/vcfs/{{chrom}}_{config['name']}_sister-species.bcf.csi", 
        chimeric_highcov_csi = f"{out_path}/vcfs/{{chrom}}_{config['name']}_chimeric-highcov.bcf.csi", 
        glimpse_imputed_csi = f"{out_path}/glimpse/{{chrom}}_{config['name']}.imputed.vcf.gz.csi" #reference panel + GLIMPSE imputed + SAMN samples
    output: f"{out_path}/mergedpanel/{{chrom}}_{config['name']}_merged.vcf.gz" #merged vcf
    run:
        tmp_out1 = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'tmp1.bcf')
        tmp_out2 = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'tmp2.bcf')
        tmp_out3 = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'tmp3.bcf')
        tmp_out4 = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'tmp4.bcf')
        shell(f"bcftools merge --force-samples -Ob -o {tmp_out1} {input.ref_panel_vcf} {input.chimeric_highcov_vcf} {input.glimpse_imputed_vcf}")
        shell(f"bcftools index -f {tmp_out1}")
        shell(f"bcftools view -R {input.ref_panel_snps} -Ob -o {tmp_out2} {tmp_out1}")
        # Note the --missing-to-ref option. I am assuming that positions not present in the reference panel but present in the sister species VCF can be filled with the reference allele in the reference panel (and the reverse for positions not present in the sister species VCF but present in the reference panel).
        # shell(f"bcftools merge -Ob -o {tmp_out3} --missing-to-ref {tmp_out2} {input.sister_species_vcf}")
        shell(f"bcftools +fill-tags -Ob -o {tmp_out3} {tmp_out2} -- -t all")
        test_individuals = pl.read_csv("output/refpanel/imputation_test_samples.txt", separator="\t", has_header=False)["column_1"].to_list()
        test_individuals_str = "^3:"+",3:".join(test_individuals) # to remove the redundant calJcac samples from the glimpse imputed VCF
        shell(f"bcftools view -Oz -o {output} --min-ac=1 --types snps -m 2 -M 2 -s {test_individuals_str} {tmp_out3}")
        shell(f"bcftools index -f {output}")
        shell(f"rm -f {tmp_out1} {tmp_out2} {tmp_out3} {tmp_out4}")
        # merged VCF should be bi-allelic except for the outgroup samples
        # ensure that any methods that expect bi-allelic sites are run on the merged VCF without the SAMN samples


## Merged VCF with Sister species

rule get_merged_sister_species_vcf:
    input: merged = f"{out_path}/mergedpanel/{{chrom}}_{config['name']}_merged.vcf.gz", sister_species = f"{out_path}/vcfs/{{chrom}}_{config['name']}_sister-species.bcf"
    output: temp(f"{out_path}/mergedpanel/{{chrom}}_{config['name']}_merged_sister-species.vcf.gz")
    run:
        tmp_out = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'tmp.bcf')
        shell(f"bcftools merge -Ou -o {tmp_out} --missing-to-ref {input.merged} {input.sister_species}")
        shell(f"bcftools +fill-tags -Oz -o {output[0]} {tmp_out} -- -t all")
        shell(f"bcftools index -f {output[0]}")
        shell(f"rm -f {tmp_out}")


## IBIS analysis with the merged panel

rule vcf_to_plink:
    input: f"{out_path}/mergedpanel/{{chrom}}_{config['name']}_merged.vcf.gz"
    output:
        bed=f"{out_path}/mergedpanel/plink/{{chrom}}_{config['name']}.bed",
        fam=f"{out_path}/mergedpanel/plink/{{chrom}}_{config['name']}.fam",
        bim=f"{out_path}/mergedpanel/plink/{{chrom}}_{config['name']}.bim"
    wildcard_constraints:
        chrom="chr[0-9]+"
    params:
    run:
        out = os.path.splitext(output["bed"])[0]
        shell("plink --memory 10000 --vcf {input[0]} --indiv-sort ascii --allow-extra-chr --set-missing-var-ids '@:#\$1,\$2' --make-bed --out {out}")

rule ibis:
    input:
        bed=f"{out_path}/mergedpanel/plink/{{chrom}}_{config['name']}.bed",
        fam=f"{out_path}/mergedpanel/plink/{{chrom}}_{config['name']}.fam",
        bim=f"{out_path}/mergedpanel/plink/{{chrom}}_{config['name']}.bim"
    output:
        ibd = f"{out_path}/mergedpanel/ibis/{{chrom}}_{config['name']}.seg"
    resources: threads=4
    params:
        hwe=0.01,
        maf=0.01,
        error_rate=0.006
    run:
        out_root = os.path.splitext(output["ibd"])[0]
        input_root = os.path.splitext(input["bed"])[0]
        tmp_bfile = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'temp')
        # Filter by HWE/MAF and sort samples by ID in one command
        shell("plink --memory 10000 --bfile {input_root} --hwe {params.hwe} --maf {params.maf} --make-bed --out {tmp_bfile}")
        # Run IBIS on sorted data
        shell("ibis {tmp_bfile}.bed {tmp_bfile}.bim {tmp_bfile}.fam -t {resources.threads} -errorRate {params.error_rate} -ibd2 -mL2 3 -hbd -printCoef -f {out_root}")

rule ibis_coef:
    input:
        bed=expand(f"{out_path}/mergedpanel/plink/{{chrom}}_{config['name']}.bed", chrom=autosomal_chroms),
        fam=expand(f"{out_path}/mergedpanel/plink/{{chrom}}_{config['name']}.fam", chrom=autosomal_chroms),
        bim=expand(f"{out_path}/mergedpanel/plink/{{chrom}}_{config['name']}.bim", chrom=autosomal_chroms),
        ibd=expand(f"{out_path}/mergedpanel/ibis/{{chrom}}_{config['name']}.seg", chrom=autosomal_chroms)
    output:
        maplen = f"{out_path}/mergedpanel/ibis/{config['name']}.maplen.tsv",
        coef = f"{out_path}/mergedpanel/ibis/kinship_coefficients_{config['name']}.coef"
    run:
        # compute total length from chrom_sizes
        shell("./scripts/maplen.awk {input.bim} > {output.maplen}")
        # grab the Total length from the output maplen
        total_len = pl.read_csv(output.maplen, has_header=True, separator="\t")["Total_length"].item()
        print(f"Total length: {total_len}")
        shell("seg2coef {total_len} {input.fam[0]} {input.ibd} > {output.coef}")

rule compare_ibis_ped:
    input:
        ibis_coef = f"{out_path}/mergedpanel/ibis/kinship_coefficients_{config['name']}.coef", king=f"{out_path}/mergedpanel/king/all_{config['name']}.kin0"
    output:
        f"{out_path}/mergedpanel/ibis/compare_ibis_ped_{config['name']}.ipynb"
    run:
        ibis_incoef = f"{out_path}/mergedpanel/ibis/chr1_{config['name']}.incoef"
        trios_outpath = output[0].replace(f"compare_ibis_ped_{config['name']}.ipynb", "trios/")
        shell("papermill scripts/compare_ibis_ped.ipynb {output} --execution-timeout 120 -p ibis_coef_path {input.ibis_coef} -p trios_outpath {trios_outpath} -p incoef_path {ibis_incoef} -p king_path {input.king}")

## Getting unrelated samples

rule get_unrelated_set:
    input: ibis_coef = f"{out_path}/mergedpanel/ibis/kinship_coefficients_{config['name']}.coef"
    output: f"{out_path}/mergedpanel/unrelated-samples_{config['name']}.txt"
    params:
        kinship_threshold = 0.0625
    run:
        ftemp = tempfile.NamedTemporaryFile()
        shell("papermill scripts/find_unrelated_set.ipynb {ftemp.name} -p path_ibis_input {input[0]} -p path_independent_out {output[0]} -p kinship_threshold {params.kinship_threshold}")

def get_sset_fname(wildcards):
    if wildcards.sset == "all":
        return f"{out_path}/ssets/all_samples_{config['name']}.txt" 
    elif wildcards.sset == "unrelated":
        return f"{out_path}/mergedpanel/unrelated-samples_{config['name']}.txt"


## Chromosome-wide PLINK analyses: KING and PCA and ADMIXTURE

rule concat_chrom_plink:
    input:
        plink_beds=[f"{out_path}/mergedpanel/plink/{chrom}_{config['name']}.bed" for chrom in autosomal_chroms],
        plink_fams=[f"{out_path}/mergedpanel/plink/{chrom}_{config['name']}.fam" for chrom in autosomal_chroms],
        plink_bims=[f"{out_path}/mergedpanel/plink/{chrom}_{config['name']}.bim" for chrom in autosomal_chroms]
    output:
        bed=f"{out_path}/mergedpanel/plink/all_{config['name']}.bed",
        fam=f"{out_path}/mergedpanel/plink/all_{config['name']}.fam",
        bim=f"{out_path}/mergedpanel/plink/all_{config['name']}.bim"
    run:
        tmp_filelist = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'filelist.txt')
        with open(tmp_filelist, 'w') as f:
            for bed in input.plink_beds:
                f.write(f"{bed.replace('.bed', '')}\n")
        plink_prefix_out = os.path.splitext(output["bed"])[0]
        shell(f"plink --merge-list {tmp_filelist} --make-bed --out {plink_prefix_out}")

rule get_fst_clusters:
    input:
        demo = "data/meta/recoded_demo.tsv",
        all_samples = get_sset_fname
    output:
        clusters = f"{out_path}/mergedpanel/fst/{{sset}}_{config['name']}.clusters"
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

rule run_fst:
    input:
        bed=f"{out_path}/mergedpanel/plink/all_{config['name']}.bed",
        fam=f"{out_path}/mergedpanel/plink/all_{config['name']}.fam",
        bim=f"{out_path}/mergedpanel/plink/all_{config['name']}.bim",
        clusters=f"{out_path}/mergedpanel/fst/{{sset}}_{config['name']}.clusters"
    output:
        f"{out_path}/mergedpanel/fst/{{sset}}_{config['name']}.fst.summary"
    run:
        bed_root = os.path.splitext(input.bed)[0]
        out_root = os.path.splitext(os.path.splitext(output[0])[0])[0]
        tmp_keep_file = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'keep.txt')
        shell(f"cut -f1,2 {input.clusters} > {tmp_keep_file}")
        keep_str = ""
        if wildcards.sset != "all":
            keep_str = f" --keep {tmp_keep_file}"
        shell(f"plink2 --threads 2 --memory 10000 --bfile {bed_root}{keep_str} --within {input.clusters} --fst CATPHENO method=hudson --out {out_root}")

rule run_king:
    input:
        bed=f"{out_path}/mergedpanel/plink/all_{config['name']}.bed",
        fam=f"{out_path}/mergedpanel/plink/all_{config['name']}.fam",
        bim=f"{out_path}/mergedpanel/plink/all_{config['name']}.bim"
    output:
        king=f"{out_path}/mergedpanel/king/all_{config['name']}.kin0"
    params:
        maf=0.01,
        hwe=0.01
    run:
        input_root = os.path.splitext(input["bed"])[0]
        out_root = os.path.splitext(output["king"])[0]
        shell("plink2 --bfile {input_root} --maf {params.maf} --hwe {params.hwe} --make-king-table --out {out_root}")

rule run_pca:
    input:
        bed=f"{out_path}/mergedpanel/plink/all_{config['name']}.bed",
        fam=f"{out_path}/mergedpanel/plink/all_{config['name']}.fam",
        bim=f"{out_path}/mergedpanel/plink/all_{config['name']}.bim",
        sample_set = get_sset_fname
    output:
        eigenval=f"{out_path}/mergedpanel/pca/{{sset}}_{config['name']}.eigenval"
    params:
        mac=2,
        hwe=0.000001, # being pretty lenient with this, because it can erase real structure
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
        pca = f"{out_path}/mergedpanel/pca/{{sset}}_{config['name']}.eigenval",
    output:
        plotted_ipynb = f"{out_path}/mergedpanel/pca/{{sset}}_{config['name']}.ipynb"
    run:
        shell(f"papermill scripts/plot_plink_pca.ipynb {output['plotted_ipynb']} -p path_meta data/meta/recoded_demo.tsv -p path_eigenval {input[0]}")

rule run_allel_analyses:
    input:
        zarr = f"{out_path}/mergedpanel/zarr/{{chrom}}_{config['name']}.zarr", acc = f"{out_path}/refpanel/zarr/callable_mcc-838-fixed.zarr"
    output:
        out_ipynb = f"{out_path}/mergedpanel/allel/{{chrom}}_{config['name']}.ipynb", out_windiv = f"{out_path}/mergedpanel/allel/{{chrom}}_cluster0_win-div.tsv", out_windxy = f"{out_path}/mergedpanel/allel/{{chrom}}_cluster0_win-dxy.tsv"
    run:
        shell(f"papermill scripts/diversity_stats_from_zarr.ipynb {output['out_ipynb']} -p zarr_path {input.zarr} -p chrom {wildcards.chrom}")

rule make_bedgraphs:
    input:
        allel = f"{out_path}/mergedpanel/allel/{{chrom}}_{config['name']}.ipynb",
        clr = f"output/sweepfinder/cluster-0_{{chrom}}_{config['name']}_results.bed", # this is coming from refpanel.smk
        div = f"{out_path}/mergedpanel/allel/{{chrom}}_cluster0_win-div.tsv",
        dxy = f"{out_path}/mergedpanel/allel/{{chrom}}_cluster0_win-dxy.tsv"
    output:
        bedgraph = f"{out_path}/tracks/{{chrom}}_cluster0_pi.bedGraph"
    run:
        temp_ipynb = tempfile.NamedTemporaryFile()
        shell(f"papermill scripts/make_bedgraph_from_stats.ipynb {temp_ipynb.name} -p path_div {input.div} -p path_dxy {input.dxy} -p path_clr {input.clr} -p path_pi_out {output['bedgraph']}")


## High-impact mutations carried per animal

rule get_high_impact_genotypes:
    input:
        vcf = ancient(config["processed_filtered_vcf_path"]),
        tsv = high_impact_tsv,
        ref = "data/ref/calJac4.fa",
    output: f"{out_path}/high_impact/genotypes_{config['name']}.tsv.gz"
    run:
        tmp_dir = tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp")
        regions, ids = f"{tmp_dir}/regions.tsv", f"{tmp_dir}/ids.txt"
        hi = pl.read_csv(input.tsv, separator="\t", infer_schema_length=0)
        hi.select("Chrom", "Position").unique().write_csv(regions, separator="\t", include_header=False)
        hi.select(pl.concat_str(["Chrom", "Position", "REF", "ALT"], separator=":")).write_csv(ids, include_header=False)
        # drop INFO (malformed Number=A ExcHet breaks norm), split multiallelics and left-align/trim
        # so alleles match the table, then keep only the listed alleles
        pipeline = " | ".join([
            f"bcftools view -R {regions} --regions-overlap pos -Ou {input.vcf}",
            "bcftools annotate -x INFO -Ou",
            f"bcftools norm -m-any -f {input.ref} -Ou",
            "bcftools annotate --set-id '%CHROM:%POS:%REF:%ALT' -Ou",
            f"bcftools view -i 'ID=@{ids}' -Ou",
            "bcftools query -f '%ID[\\t%GT]\\n'",
        ])
        header = f"printf 'ID\\t'; bcftools query -l {input.vcf} | paste -sd '\\t'"
        shell(f"({header}; {pipeline}) | gzip -c > {output}")
        shell(f"rm -rf {tmp_dir}")

rule annotate_high_impact_variants:
    input: high_impact_tsv
    output: f"{out_path}/high_impact/high_impact_mutations_filters_{config['name']}.tsv"
    run:
        # the input table plus one column per filter step:
        #   pLoF: stop-gained, frameshift, canonical splice donor/acceptor (start/stop-lost and in-frame are not)
        #   last_exon: a stop-gained/frameshift variant in the transcript's last exon (Exon "k/n" with k = n), which
        consequence = pl.col("Mutation Type")
        exon = pl.col("Exon").str.split("/")
        out = (
            pl.read_csv(input[0], separator="\t", infer_schema_length=0)
            .with_columns(pLoF=consequence.str.contains("stop_gained|frameshift_variant|splice_donor_variant|splice_acceptor_variant"),
                          last_exon=consequence.str.contains("stop_gained|frameshift_variant") & (exon.list.first() == exon.list.last()))
        )
        print(f"{out.height} variants: {out['pLoF'].sum()} pLoF, of which {out['last_exon'].sum()} in the last exon")
        out.write_csv(output[0], separator="\t")

rule tabulate_high_impact_carriers:
    input:
        geno = f"{out_path}/high_impact/genotypes_{config['name']}.tsv.gz",
        variants = f"{out_path}/high_impact/high_impact_mutations_filters_{config['name']}.tsv",
        seq_stats = "output/joined_type-diversity-roh-depth_metadata.tsv",       # average_depth, is_vaf_outlier
        clingen = "data/meta/ClinGen_gene_curation_list_GRCh38_20261214.tsv",   # human haploinsufficiency scores
    output: f"{out_path}/high_impact/variants_{config['name']}.tsv"
    params:
        min_depth = 10,   # cohort: MCC animals with mean depth above this, VAF outliers (mixed genomes) excluded
        rare_af = 0.05,   # rare: cohort AF at most this
    run:
        # one row per variant: annotations, filter steps, ClinGen score, OMIM recessive flag, allele and homozygote counts
        hi = (
            pl.read_csv(input.variants, separator="\t", infer_schema_length=0)
            .select(pl.concat_str(["Chrom", "Position", "REF", "ALT"], separator=":").alias("ID"),
                    pl.col("Highly Impacted Gene").alias("gene"),
                    pl.col("Mutation Type").alias("mutation_type"),
                    pl.col("NIMH Trait").alias("nimh_trait"),
                    pl.col("NIMH Trait").fill_null("").str.contains("NDD").alias("NDD"),
                    pl.col("Phenotype").alias("omim_phenotype"),
                    pl.col("pLoF") == "true", pl.col("last_exon") == "true",
                    pl.col("AC").cast(pl.Int64).alias("table_AC"),
                    pl.col("# Homozygous").cast(pl.Int64).alias("table_n_hom"))
            .with_columns(
                strict_plof=pl.col("pLoF") & ~pl.col("last_exon"),
                # OMIM recessive disease gene: at least one phenotype entry inherited autosomal recessively, leaving
                # out non-diseases [..], susceptibilities {..} and provisional ?.. entries
                omim_recessive=pl.col("omim_phenotype").fill_null("").str.split(";").list.eval(
                    pl.element().str.contains("Autosomalrecessive") & ~pl.element().str.contains(r"^[\[\{\?]")).list.any(),
            )
        )
        assert hi["ID"].is_unique().all(), "duplicate variants in high-impact table"

        # ClinGen haploinsufficiency score by gene symbol (3 sufficient, 2 some, 1 little, 0 none, 30 recessive, 40 unlikely)
        clingen = (
            pl.read_csv(input.clingen, separator="\t", skip_rows=5, infer_schema_length=0)
            .select(pl.col("#Gene Symbol").alias("gene"),
                    pl.col("Haploinsufficiency Score").cast(pl.Int64, strict=False).alias("clingen_HI"))
            .unique("gene")
        )

        stats = pl.read_csv(input.seq_stats, separator="\t", infer_schema_length=10000)
        cohort = stats.filter((pl.col("average_depth") > params.min_depth) & ~pl.col("is_vaf_outlier").fill_null(False))["mcc_id"]
        gt = (
            pl.read_csv(input.geno, separator="\t", infer_schema_length=0)
            .unique("ID", keep="first")
            .unpivot(index="ID", variable_name="sample", value_name="GT")
            .with_columns(called=~pl.col("GT").str.contains(".", literal=True))
            .with_columns(dosage=pl.when("called").then(pl.col("GT").str.count_matches("1")),
                          ploidy=pl.when("called").then(pl.col("GT").str.count_matches("[01]")),
                          in_cohort=pl.col("sample").str.replace(r"^MCC(\d{4})$", "MCC0$1").is_in(cohort.to_list()))   # VCF: MCC1199
        )

        # every variant was genotyped, and its AC over all samples matches the table's
        all_samples = gt.group_by("ID").agg(AC=pl.col("dosage").sum(), n_hom=(pl.col("dosage") == 2).sum())
        check = hi.join(all_samples, on="ID", how="left")
        assert check["AC"].null_count() == 0, f"not in the VCF: {check.filter(pl.col('AC').is_null())['ID'].to_list()}"
        assert (check["AC"] == check["table_AC"]).all(), f"AC differs from the table: {check.filter(pl.col('AC') != pl.col('table_AC'))}"
        print(f"{(check['n_hom'] != check['table_n_hom']).sum()} variants where the recounted homozygotes (all samples) "
              f"differ from the table's # Homozygous")

        counts = (
            gt.filter("in_cohort")
            .group_by("ID")
            .agg(cohort_n_called=pl.col("called").sum(), cohort_AC=pl.col("dosage").sum(), cohort_AN=pl.col("ploidy").sum(),
                 cohort_n_hom=(pl.col("dosage") == 2).sum())
            .with_columns(cohort_AF=pl.col("cohort_AC") / pl.col("cohort_AN"))
            .with_columns(rare=pl.col("cohort_AF") <= params.rare_af)
        )
        out = (hi.join(clingen, on="gene", how="left").join(all_samples.select("ID", "n_hom"), on="ID", how="left")
                 .join(counts, on="ID", how="left").sort("ID"))
        rec = out.filter(pl.col("strict_plof") & pl.col("omim_recessive"))
        print(f"cohort: {gt.filter('in_cohort')['sample'].n_unique()} animals; {out.height} variants, "
              f"{out['strict_plof'].sum()} strict pLoF ({out.filter('strict_plof')['rare'].sum()} rare), "
              f"{out.filter('strict_plof')['clingen_HI'].eq(3).sum()} in ClinGen HI 3 genes, {rec.height} in OMIM recessive "
              f"disease genes ({rec.filter(pl.col('cohort_n_hom') > 0).height} with a homozygote in the cohort)")
        out.select("ID", "gene", "mutation_type", "nimh_trait", "NDD", "clingen_HI", "omim_recessive", "omim_phenotype",
                   "pLoF", "last_exon", "strict_plof", "n_hom", "cohort_n_called", "cohort_AC", "cohort_AN", "cohort_AF",
                   "cohort_n_hom", "rare").write_csv(output[0], separator="\t")

## GARLIC ROH

rule get_centromere:
    output: f"{out_path}/mergedpanel/garlic/calJac4.centromere"
    run:
        tmp_txtgz = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'gap.txt.gz')
        tmp_txt = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'gap.txt')
        shell("wget https://hgdownload.soe.ucsc.edu/goldenPath/calJac4/database/gap.txt.gz -O {tmp_txtgz}")
        shell("gunzip -c {tmp_txtgz} > {tmp_txt}")
        shell("awk '{{if($8 == \"centromere\") print $2,$3,$4}}' {tmp_txt} > {output}")

rule garlic:
    input: bed=f"{out_path}/mergedpanel/plink/all_{config['name']}.bed", fam=f"{out_path}/mergedpanel/plink/all_{config['name']}.fam", bim=f"{out_path}/mergedpanel/plink/all_{config['name']}.bim", centromere=f"{out_path}/mergedpanel/garlic/calJac4.centromere"
    output: garlic=f"{out_path}/mergedpanel/garlic/all_{config['name']}.log", roh_tsv = f"{out_path}/mergedpanel/garlic/all_{config['name']}.roh.tsv"
    resources: threads=6
    run:
        # convert ped and fam to tped and tfam
        out = os.path.splitext(output["garlic"])[0]
        inp = os.path.splitext(input["bed"])[0]
        shell("plink -bfile {inp} --recode transpose --out {out}")
        shell("awk '{{$1=\"MCC\"; print}}' OFS=\" \" {out}.tfam > {out}_tmp.tfam")
        for chrom in chrom_sizes["chromosome"]:
            shell("echo '{chrom} 0 1' >> {out}.centromere")
        shell("mv {out}_tmp.tfam {out}.tfam")
        shell("garlic --tped {out}.tped --tfam {out}.tfam --error 0.001 --winsize 100 --threads {threads} --centromere {out}.centromere --resample 40 --out {out}")
        shell("./scripts/bedwtrack_to_table.awk {out}.roh.bed > {output.roh_tsv}")
        shell("rm {out}.centromere {out}.*tfam {out}.tped")

## HAPLONET

rule get_unrelated_bcf:
    input: input_vcf=f"{out_path}/mergedpanel/{{chrom}}_{config['name']}_merged.vcf.gz", unrelated_samples=f"{out_path}/mergedpanel/unrelated-samples_{config['name']}.txt"
    output: f"{out_path}/mergedpanel/bcfs/{{chrom}}_{config['name']}_merged.unrelated.bcf"
    run:
        shell(f"bcftools view -S {input.unrelated_samples} {input.input_vcf} -Ob -o {output}")

rule haplonet_samples:
    input:
        bcf = f"{out_path}/mergedpanel/bcfs/chr1_{config['name']}_merged.unrelated.bcf"
    output:
        samples = f"{out_path}/mergedpanel/haplonet/{config['name']}.samples"
    run:
        shell(f"bcftools query -l {input.bcf} > {output}")

rule haplonet_train:
    input:
        bcf = f"{out_path}/mergedpanel/bcfs/{{chrom}}_{config['name']}_merged.unrelated.bcf"
    output:
        f"{out_path}/mergedpanel/haplonet/{{chrom}}_{config['name']}.loglike.npy"
    resources: threads=8
    run:
        out_root = output[0].replace(".loglike.npy", "")
        shell("haplonet train --vcf {input.bcf} --out {out_root} --threads {resources.threads}")

rule haplonet_pca:
    input: expand(f"{out_path}/mergedpanel/haplonet/{{chrom}}_{config['name']}.loglike.npy", chrom=autosomal_chroms)
    output: f"{out_path}/mergedpanel/haplonet/pca_{config['name']}.eigenvecs"
    resources: threads=8
    run:
        out_root = output[0].replace(".eigenvecs", "")
        tmp_filelist = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'haplonet.filelist')
        with open(tmp_filelist, 'w') as f:
            for fname in input:
                f.write(f"{fname}\n")
        shell(f"haplonet pca --filelist {tmp_filelist} --threads {resources.threads} --n_eig 30 --out {out_root}")

rule modify_haplonet_pca_files:
    input: eigenvecs=f"{out_path}/mergedpanel/haplonet/pca_{config['name']}.eigenvecs",samples=f"{out_path}/mergedpanel/haplonet/{config['name']}.samples" 
    output:
        eigenval = f"{out_path}/mergedpanel/haplonet/pca_{config['name']}.eigenval",
        eigenvec = f"{out_path}/mergedpanel/haplonet/pca_{config['name']}.eigenvec"
    run:
        shell(f"paste -d ' ' {input.samples} {input.samples} {input.eigenvecs}  > {output.eigenvec}") # FID, SID, PCS
        #shell(f"sed -i 's/ /\\t/g' {output.eigenvec}")
        path_eigenval = input.eigenvecs.replace(".eigenvecs", ".eigenval")
        path_eigenvals = path_eigenval+"s"
        shell(f"cp {path_eigenvals} {path_eigenval}")

rule plot_haplonet_pca:
    input:
        eigenval = f"{out_path}/mergedpanel/haplonet/pca_{config['name']}.eigenval",
    output:
        plotted_ipynb = f"{out_path}/mergedpanel/haplonet/pca_{config['name']}.ipynb"
    run:
        shell(f"papermill scripts/plot_plink_pca.ipynb {output['plotted_ipynb']} -p path_eigenval {input.eigenval}")

rule haplonet_admix:
    input: expand(f"{out_path}/mergedpanel/haplonet/{{chrom}}_{config['name']}.loglike.npy", chrom=autosomal_chroms)
    output: f"{out_path}/mergedpanel/haplonet/admix_{config['name']}.k{{k}}.q"
    resources: threads=6
    run:
        k = wildcards.k
        out_root = output[0].replace(".q", "")
        tmp_filelist = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'haplonet.filelist')
        with open(tmp_filelist, 'w') as f:
            for fname in input:
                f.write(f"{fname}\n")
        shell(f"haplonet admix --filelist {tmp_filelist} --K {k} --threads {resources.threads} --seed 123 --out {out_root}")


## Zarr

rule convert_chr_to_zarr:
    input: vcf=f"{out_path}/mergedpanel/{{chrom}}_{config['name']}_merged_sister-species.vcf.gz"
    output: directory(f"{out_path}/mergedpanel/zarr/{{chrom}}_{config['name']}.zarr")
    run:
        exploded = os.path.splitext(output[0])[0] + ".exploded"
        json = os.path.splitext(output[0])[0] + ".json"
        shell(f"vcf2zarr explode --force {input.vcf} {exploded}")
        # had to remove hig bc it has a max of 4 alt alleles, whereas other fields had 11
        shell(f"vcf2zarr mkschema {exploded} | jq 'del(.fields[] | select((.name == \"call_PL\") or (.name == \"variant_HIG\") or (.name ==\"variant_IMPACT\"))) | del(.contigs[] | select(.id != \"{wildcards.chrom}\"))' > {json}")
        shell(f"vcf2zarr encode {exploded} {output} --schema {json}")
        shell(f"rm -r {exploded}")

rule create_kuhli_acc_mask:
    input:  f"output/callable/gvcf/SAMN03275522_10.callable.bed"
    output: directory(f"{out_path}/mergedpanel/zarr/kuhli_callable_{config['name']}.zarr/{{chrom}}")
    resources: threads=1
    run:
        output_path = output[0].replace(f"/{wildcards.chrom}", "")
        root = zarr.open(output_path, mode='a')
        file = tempfile.NamedTemporaryFile()
        note_out = file.name
        shell("papermill scripts/bed_to_accessibility.ipynb {note_out} -p path_chroms {path_to_chrom_sizes} -p chrom {wildcards.chrom} -p bed_path {input[0]} -p output_path {output_path}")
        file.close()

## Phasing using SHAPEIT5

rule phase_common_chunk:
    input:
    output:
    shell:
        """
        phase_common --input wgs/target.unrelated.bcf --pedigree info/target.family.fam --filter-maf 0.001 --region 1:1-6000000 --map info/chr1.gmap.gz --output tmp/target.scaffold.chunk0.bcf --thread 8
        """

rule ligate_phased_common:
    input:
    output:
    shell:
        """
        ligate --input tmp/files.txt --output tmp/target.scaffold.bcf --thread 8 --index
        """

rule phase_rare:
    input:
    output:
    shell:
        """
        phase_rare --input wgs/target.unrelated.bcf --pedigree info/target.family.fam --scaffold tmp/target.scaffold.bcf --map info/chr1.gmap.gz --input-region $IRG --scaffold-region $SRG --output tmp/target.phased.chunk$CHK\.bcf  --thread 8
        """ # .fam is kidid, fatherid, motherid separated by tabs

rule concat_fully_phased:
    input:
    output:
    shell:
        """
        bcftools concat --naive -f tmp/files.txt -o target.phased.bcf --threads 8
        """

rule benchmark_switch_rate:
    input:
    output:
    shell:
        """
        # remove target parents
        cat info/target.family.fam | cut -f2- | tr "\t" "\n" > parents.txt
        bcftools view -Ob -o benchmark.data.bcf -S ^parents.txt array/target.family.bcf
        bcftools index benchmark.data.bcf
        # phase
        phase_common --input benchmark.data.bcf --region 1 --map info/chr1.gmap.gz --output target.phased.bcf --thread 8
        # switch rate
        switch --validation array/target.family.bcf --estimation target.phased.bcf --pedigree info/target.family.fam --region 1 --output target.phased --thread 8
        """
