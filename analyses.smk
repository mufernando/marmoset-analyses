# original vcf: all samples
import polars as pl

# Config
configfile: "config/mcc_838_fixed.yaml"

# Essential paths
out_path = "output"
path_to_chrom_sizes = "data/ref/calJac4.chrom.sizes"
path_high_coverage_samples = f"output/mosdepth/high_coverage_samples_{config['name']}.txt"
test_individuals = ["MCC11934","MCC04937"] 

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

# Define KING output
king_out = [f"{out_path}/mergedpanel/king/all_{config['name']}.kin0"]

# Define PCA output
pca_out = [f"{out_path}/mergedpanel/pca/all_{config['name']}.eigenval"]


rule all:
    input: merged_out, ibis_out, king_out, pca_out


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
    input: f"{out_path}/ssets/all_samples_{config['name']}.txt"
    output: f"{out_path}/ssets/chimeric_highcov_samples_{config['name']}.txt"
    run:
        vcf_samples = set(pl.read_csv(input[0], separator="\t", has_header=False)["column_1"].to_list())
        demo = pl.read_csv("data/meta/recoded_demo.tsv", separator="\t")
        high_coverage_samples = set(pl.read_csv(path_high_coverage_samples, separator="\t", has_header=False)["column_1"].to_list())
        chimeric_samples = set(demo.filter(pl.col("recoded_source").is_in(["CLEA","CAS"]))["id"].to_list())
        chimeric_highcov_samples = set(chimeric_samples.intersection(high_coverage_samples))
        chimeric_highcov_vcf_samples = list(vcf_samples.intersection(chimeric_highcov_samples))
        df = pl.DataFrame({"column_1": chimeric_highcov_vcf_samples})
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
    input: f"{out_path}/vcfs/{{chrom}}_{config['name']}.unfiltered.vcf.gz", f"{out_path}/ssets/sister-species_samples_{config['name']}.txt" #original vcf, SAMPLES file
    output: f"{out_path}/vcfs/{{chrom}}_{config['name']}_sister-species.bcf" #sister species vcf
    run:
        shell(f"bcftools view -S {input[1]} --min-ac=1 --types snps -m 2 -M 2 -Ob -o {output} {input[0]} ")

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
        shell(f"bcftools merge --force-samples -Ob -o {tmp_out1} {input.ref_panel_vcf} {input.trio_vcf} {input.chimeric_highcov_vcf} {input.glimpse_imputed_vcf}")
        shell(f"bcftools index -f {tmp_out1}")
        shell(f"bcftools view -R {input.ref_panel_snps} -Ob -o {tmp_out2} {tmp_out1}")
        # Note the --missing-to-ref option. I am assuming that positions not present in the reference panel but present in the sister species VCF can be filled with the reference allele in the reference panel (and the reverse for positions not present in the sister species VCF but present in the reference panel).
        # shell(f"bcftools merge -Ob -o {tmp_out3} --missing-to-ref {tmp_out2} {input.sister_species_vcf}")
        shell(f"bcftools +fill-tags -Ob -o {tmp_out3} {tmp_out2} -- -t all")
        test_individuals_str = "^4:"+",4:".join(test_individuals)
        shell(f"bcftools view -Oz -o {output} --min-ac=1 --types snps -m 2 -M 2 -s {test_individuals_str} {tmp_out3}")
        shell(f"bcftools index -f {output}")
        shell(f"rm -f {tmp_out1} {tmp_out2} {tmp_out3} {tmp_out4}")
        # merged VCF should be bi-allelic except for the outgroup samples
        # ensure that any methods that expect bi-allelic sites are run on the merged VCF without the SAMN samples


## Phasing with SHAPEIT5


## IBIS analysis with the merged panel

rule vcf_to_plink:
    input: f"{out_path}/mergedpanel/{{chrom}}_{config['name']}_merged.vcf.gz"
    output:
        bed=temp(f"{out_path}/mergedpanel/plink/{{chrom}}_{config['name']}.bed"),
        fam=temp(f"{out_path}/mergedpanel/plink/{{chrom}}_{config['name']}.fam"),
        bim=temp(f"{out_path}/mergedpanel/plink/{{chrom}}_{config['name']}.bim")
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
        maf=0.01
    run:
        out_root = os.path.splitext(output["ibd"])[0]
        input_root = os.path.splitext(input["bed"])[0]
        tmp_bfile = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'temp')
        # Filter by HWE/MAF and sort samples by ID in one command
        shell("plink --memory 10000 --bfile {input_root} --hwe {params.hwe} --maf {params.maf} --make-bed --out {tmp_bfile}")
        # Run IBIS on sorted data
        shell("ibis {tmp_bfile}.bed {tmp_bfile}.bim {tmp_bfile}.fam -t {resources.threads} -ibd2 -mL2 3 -hbd -printCoef -f {out_root}")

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
        return f"{out_path}/ssets/highcov_notchimeric_samples_{config['name']}.txt"
    elif wildcards.sset == "unrelated":
        return f"{out_path}/mergedpanel/unrelated-samples_{config['name']}.txt"


## Chromosome-wide PLINK analyses: KING and PCA and ADMIXTURE

rule concat_chrom_plink:
    input:
        plink_beds=[f"{out_path}/mergedpanel/plink/{chrom}_{config['name']}.bed" for chrom in autosomal_chroms],
        plink_fams=[f"{out_path}/mergedpanel/plink/{chrom}_{config['name']}.fam" for chrom in autosomal_chroms],
        plink_bims=[f"{out_path}/mergedpanel/plink/{chrom}_{config['name']}.bim" for chrom in autosomal_chroms]
    output:
        bed=temp(f"{out_path}/mergedpanel/plink/all_{config['name']}.bed"),
        fam=temp(f"{out_path}/mergedpanel/plink/all_{config['name']}.fam"),
        bim=temp(f"{out_path}/mergedpanel/plink/all_{config['name']}.bim")
    run:
        tmp_filelist = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'filelist.txt')
        with open(tmp_filelist, 'w') as f:
            for bed in input.plink_beds:
                f.write(f"{bed.replace('.bed', '')}\n")
        plink_prefix_out = os.path.splitext(output["bed"])[0]
        shell(f"plink --merge-list {tmp_filelist} --make-bed --out {plink_prefix_out}")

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

rule cross_validation_admixture:
    input:
        bed=f"{out_path}/mergedpanel/plink/all_{config['name']}.bed",
        fam=f"{out_path}/mergedpanel/plink/all_{config['name']}.fam",
        bim=f"{out_path}/mergedpanel/plink/all_{config['name']}.bim",
        pca = f"{out_path}/mergedpanel/pca/{{sset}}_{config['name']}.eigenval",
        sample_set = get_sset_fname
    output:
        cv_output = f"{out_path}/mergedpanel/admixture/{{sset}}_{config['name']}_{{K}}.out",
        P_output = f"{out_path}/mergedpanel/admixture/{{sset}}_{config['name']}.{{K}}.P",
        Q_output = f"{out_path}/mergedpanel/admixture/{{sset}}_{config['name']}.{{K}}.Q"
    run:
        input_root = os.path.splitext(input["bed"])[0]
        pca_root = os.path.splitext(input["pca"])[0]
        pruned_root = f"{input_root}_{wildcards.sset}_pruned"
        shell(f"plink --threads 2 --memory 10000 --bfile {input_root} --extract {pca_root}.prune.in --keep-fam {input.sample_set} --make-bed --out {pruned_root}")
        shell(f"admixture --cv {pruned_root}.bed {wildcards.K} | tee {output.cv_output}")
        # for some weird reason, admixture outputs the P/Q files to the current dir
        pruned_basename = os.path.basename(pruned_root)
        shell(f"mv {pruned_basename}.{wildcards.K}.P {output.P_output}")
        shell(f"mv {pruned_basename}.{wildcards.K}.Q {output.Q_output}")

rule merge_and_plot_cv:
    input:
        [f"{out_path}/mergedpanel/admixture/{{sset}}_{config['name']}_{K}.out" for K in range(1,9)]
    output:
        tsv=f"{out_path}/mergedpanel/admixture/CV_{{sset}}_{config['name']}.tsv",
        pdf=f"{out_path}/mergedpanel/admixture/CV_{{sset}}_{config['name']}.pdf"
    run:
        shell(f"rm -f tmp_cv_filtered_{wildcards.sset}.out")
        for f in input:
            shell(f"grep -h CV {f} >> tmp_cv_filtered_{wildcards.sset}.out")
        k,cv = read_admixture_cv(f"tmp_cv_filtered_{wildcards.sset}.out")
        df = pl.DataFrame({"K": k, "CV": cv})
        chart = alt.Chart(df).mark_line(point=True).encode(
            x=alt.X('K:O', title='Number of Clusters (K)'),
            y=alt.Y('CV:Q', title='Cross-Validation Error'),
            tooltip=['K', 'CV']
        )
        # Save the plot
        df.write_csv(output.tsv)
        chart.save(output.pdf)


