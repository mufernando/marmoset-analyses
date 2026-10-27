import polars as pl
import math
out_path = "output"
samples_path = "data/meta/samples_bcram_gvcf.tsv"
path_to_fasta = "data/ref/calJac4.fa"
path_to_chrom_sizes = "data/ref/calJac4.chrom.sizes"
path_high_coverage_samples = f"output/mosdepth/high_coverage_samples_{config['name']}.txt"
path_qual_stats = f"output/bcfstats/plots_all_{config['name']}/vc_qual_stats.tsv"

# Read samples metadata
samples = pl.read_csv(samples_path, separator="\t", has_header=True)
high_coverage_samples = pl.read_csv(path_high_coverage_samples, separator="\t", has_header=False)["column_1"].to_list()
low_coverage_samples = list(set(samples["mcc_id"]) - set(high_coverage_samples) - set(["SAMN03275523", "SAMN03275522"]))
qual_stats = pl.read_csv(path_qual_stats, separator="\t", has_header=True)

# Read chrom sizes metadata
chrom_sizes = pl.read_csv(path_to_chrom_sizes, separator="\t", has_header=False)
chrom_sizes = chrom_sizes.rename({"column_1": "chromosome", "column_2": "size"})
chrom_sizes = chrom_sizes.filter(
    ~(
        pl.col("chromosome").str.contains("Un") |
        pl.col("chromosome").str.contains("M") |
        pl.col("chromosome").str.contains("random") 
    )
)
selected_chroms = ["chr1", "chr2", "chr5", "chr10", "chr20"]
autosomal_chroms = chrom_sizes.filter(~(pl.col("chromosome").str.contains("X") | pl.col("chromosome").str.contains("Y")))["chromosome"].to_list()
all_chroms = chrom_sizes["chromosome"].to_list()


# Outputs

phased_out = [f"{out_path}/glimpse/{chrom}_{config['name']}.imputed.vcf.gz" for chrom in autosomal_chroms] # .phased samples phasing, but we will do phasing later with SHAPETI5
concordance_out = ["output/glimpse/concordance_plots.done"]
samples_out = [f"{out_path}/glimpse/imputed_samples_{config['name']}.txt"]


rule all:
    input: phased_out, concordance_out, samples_out

rule get_test_individuals:
    input: ibis = "output/refpanel/ibis/kinship_coefficients_mcc-838-fixed.coef", meta = "output/refpanel/imputation_test_samples.txt"
    output: txt_out = "output/refpanel/imputation_test_samples.txt", ipynb_out = "output/refpanel/imputation_test_samples.ipynb"
    run:
        shell("papermill scripts/find_imputation_test_individuals.ipynb {output.ipynb_out} -p path_ibis {input.ibis} -p path_meta {input.meta} -p path_out {output.txt_out}")

rule index_vcf:
    input: f"{out_path}/eagle/{{chrom}}_{config['name']}_highcov-notchimeric.phased.vcf.gz"
    output: f"{out_path}/eagle/{{chrom}}_{config['name']}_highcov-notchimeric.phased.vcf.gz.csi"
    wildcard_constraints: chrom = "chr.+"
    run:
        shell("bcftools index -f {input}")

rule remove_test_ind_from_panel:
    input: vcf = f"{out_path}/eagle/{{chrom}}_{config['name']}_highcov-notchimeric.phased.vcf.gz", vcf_csi = f"{out_path}/eagle/{{chrom}}_{config['name']}_highcov-notchimeric.phased.vcf.gz.csi", test_inds = "output/refpanel/imputation_test_samples.txt"
    output: f"{out_path}/eagle/{{chrom}}_{config['name']}_highcov-notchimeric.no-test-ind.phased.vcf.gz", f"{out_path}/eagle/{{chrom}}_{config['name']}_highcov-notchimeric.no-test-ind.phased.vcf.gz.csi"
    run:
        shell("bcftools view -S ^{input.test_inds} -m2 -M2 --min-ac=1 {input.vcf} -Oz -o {output[0]}")
        shell("bcftools index -f {output[0]}")

def get_depth(wildcards):
    return qual_stats.filter(pl.col("sample") == wildcards.sample, pl.col("chrom")=="all")["overall_mean_depth"].item()

checkpoint wait_for_test_individuals:
    input: "output/refpanel/imputation_test_samples.txt"
    output: touch("output/refpanel/imputation_test_samples.done")

def get_sample_bam(wildcards):
    checkpoints.wait_for_test_individuals.get()
    test_individuals = pl.read_csv("output/refpanel/imputation_test_samples.txt", has_header=False, separator="\t")["column_1"].to_list()
    if wildcards.sample in test_individuals:
        return f"{out_path}/glimpse/test_ind/downsampled-bam_{wildcards.sample}.cram"
    else:
        try:
            path_to_bam = samples.filter(pl.col("mcc_id") == wildcards.sample)["bcram_path"].item()
            if not path_to_bam:
                raise ValueError(f"No BAM path found for sample {wildcards.sample}")
            return path_to_bam
        except Exception as e:
            print(f"Error getting BAM path for sample {wildcards.sample}: {str(e)}")
            raise

rule downsample_test_ind:
    input: lambda wildcards: samples.filter(pl.col("mcc_id") == wildcards.sample)["bcram_path"].item()
    params: original_depth = get_depth, target_depth = 4
    output: f"{out_path}/glimpse/test_ind/downsampled-bam_{{sample}}.cram"
    run:
        subsample_proportion = round(params.target_depth/params.original_depth, 6)
        shell(f"samtools view -T {path_to_fasta} --subsample-seed 123 --subsample {subsample_proportion} -bo {output[0]} {input[0]}")
        shell("samtools index {output[0]}")

rule extract_variable_sites:
    input: f"{out_path}/eagle/{{chrom}}_{config['name']}_highcov-notchimeric.no-test-ind.phased.vcf.gz", f"{out_path}/eagle/{{chrom}}_{config['name']}_highcov-notchimeric.no-test-ind.phased.vcf.gz.csi"
    output: f"{out_path}/glimpse/{{chrom}}_{config['name']}.variable-sites.tsv.gz"
    run:
        # ASSUMING THAT THE INPUT IS BI-ALLELIC SNPS ONLY
        shell("bcftools query -f '%CHROM\t%POS\t%REF,%ALT\n' {input[0]} | bgzip -c > {output}")
        shell("tabix -s1 -b2 -e2 {output}")

rule create_generic_gmap:
    output: f"{out_path}/glimpse/{{chrom}}_1cMperMb.gmap" 
    run:
        chrom_size = chrom_sizes.filter(pl.col("chromosome") == wildcards.chrom)["size"].item()
        chrom = wildcards.chrom.replace("chr", "")
        df = pl.DataFrame({
            "pos": [0, chrom_size],
            "chr": [chrom, chrom],
            "cM": [0, math.ceil(chrom_size/1_000_000)]
        })
        df.write_csv(output[0], separator="\t")


rule compute_GLs:
    input: 
        ref_vcf = f"{out_path}/eagle/{{chrom}}_{config['name']}_highcov-notchimeric.no-test-ind.phased.vcf.gz", 
        var_sites = f"{out_path}/glimpse/{{chrom}}_{config['name']}.variable-sites.tsv.gz", 
        sample_bam = get_sample_bam
    output: 
        f"{out_path}/glimpse/gls/{{chrom}}_{{sample}}_{config['name']}.vcf.gz", 
        f"{out_path}/glimpse/gls/{{chrom}}_{{sample}}_{config['name']}.vcf.gz.csi"
    wildcard_constraints:
        sample = "MCC.*"
    run:
        tmp_out = f"{out_path}/glimpse/gls/{wildcards.chrom}_{wildcards.sample}_{config['name']}_temp.vcf.gz"
        tmp_sample_file = f"{out_path}/glimpse/gls/{wildcards.chrom}_{wildcards.sample}_{config['name']}_temp.samples"
        
        shell(f"echo {wildcards.sample} > {tmp_sample_file}")

        shell("bcftools mpileup -f {path_to_fasta} -I -E -a 'FORMAT/DP' -T {input.ref_vcf} -r {wildcards.chrom} {input.sample_bam} -Ou | bcftools call -Aim -C alleles -T {input.var_sites} -Oz -o {tmp_out}")
        
        # Rename sample to match wildcard
        shell("bcftools reheader --samples {tmp_sample_file} {tmp_out} -o {output[0]}")
        
        # Index final output
        shell("bcftools index -f {output[0]}")
        
        # Clean up temp file
        shell("rm {tmp_out} {tmp_sample_file}")

def get_merge_gl_inputs(wildcards):
    checkpoints.wait_for_test_individuals.get()
    test_individuals = pl.read_csv("output/refpanel/imputation_test_samples.txt", has_header=False, separator="\t")["column_1"].to_list()
    return [f"{out_path}/glimpse/gls/{{chrom}}_{sample}_{config['name']}.vcf.gz" for sample in low_coverage_samples+test_individuals]

rule merge_GLs:
    input: get_merge_gl_inputs
    output: f"{out_path}/glimpse/gls/{{chrom}}_{config['name']}.vcf.gz"
    wildcard_constraints:
        chrom = "chr[0-9]+"
    shell:
        """
        bcftools merge {input} -Oz -o {output}
        bcftools index -f {output}
        """

rule chunk_chrom:
    input: f"{out_path}/eagle/{{chrom}}_{config['name']}_highcov-notchimeric.no-test-ind.phased.vcf.gz", f"{out_path}/eagle/{{chrom}}_{config['name']}_highcov-notchimeric.no-test-ind.phased.vcf.gz.csi"
    output: f"{out_path}/glimpse/chunks/{{chrom}}_{config['name']}.txt"
    container: "glimpse.sif"
    shell:
        """
        cd /mnt/scratch/rodrigmu/marmoset-analyses
        GLIMPSE_chunk_v1.1.1 --input {input[0]} --region {wildcards.chrom} --window-size 2000000 --buffer-size 200000 --output {output}
        """

rule run_GLIMPSE:
    input: vcf=f"{out_path}/glimpse/gls/{{chrom}}_{config['name']}.vcf.gz", ref=f"{out_path}/eagle/{{chrom}}_{config['name']}_highcov-notchimeric.no-test-ind.phased.vcf.gz", chunks=f"{out_path}/glimpse/chunks/{{chrom}}_{config['name']}.txt", gmap=f"{out_path}/glimpse/{{chrom}}_1cMperMb.gmap"
    output: f"{out_path}/glimpse/gls/{{chrom}}_{{chunk}}_{config['name']}.vcf.gz"
    container: "glimpse.sif"
    wildcard_constraints:
        chunk = "[0-9]+"
    resources:
        threads = 4
    shell:
        """
        cd /mnt/scratch/rodrigmu/marmoset-analyses
        irg=$(awk -v chunk={wildcards.chunk} 'NR==(chunk+1) {{print $3}}' {input.chunks})
        org=$(awk -v chunk={wildcards.chunk} 'NR==(chunk+1) {{print $4}}' {input.chunks})
        GLIMPSE_phase_v1.1.1 --input {input.vcf} --reference {input.ref} --map {input.gmap} --input-region $irg --output-region $org --output {output} --thread {resources.threads}
        bcftools index -f {output}
        """
        # TBD: --impute-reference-only-variants, will impute variants not seen by the caller/reads but that is present in the reference panel

checkpoint check_chunks:
    input: f"{out_path}/glimpse/chunks/{{chrom}}_{config['name']}.txt"
    output: touch(f"{out_path}/glimpse/chunks/{{chrom}}_{config['name']}.done")

def aggregate_glimpse_chunk_outputs(wildcards):
    checkpoints.check_chunks.get(**wildcards)
    chunks = pl.read_csv(f"{out_path}/glimpse/chunks/{wildcards.chrom}_{config['name']}.txt", separator="\t", has_header=False)
    out_files = []
    i = 0
    for row in chunks.iter_rows(named=True):
        out_files.append(f"{out_path}/glimpse/gls/{wildcards.chrom}_{i}_{config['name']}.vcf.gz")
        i += 1
    return out_files

rule ligate_glimpse_chunks:
    input: aggregate_glimpse_chunk_outputs
    output: f"{out_path}/glimpse/{{chrom}}_{config['name']}.imputed.vcf.gz"
    container: "glimpse.sif"
    params:
        name = config['name']
    shell:
        """
        cd /mnt/scratch/rodrigmu/marmoset-analyses
        ls {input} | sort -V > files-to-ligate_{wildcards.chrom}_{params.name}.txt
        GLIMPSE_ligate_v1.1.1 --input files-to-ligate_{wildcards.chrom}_{params.name}.txt --output {output}
        bcftools index -f {output}
        rm files-to-ligate_{wildcards.chrom}_{params.name}.txt
        """

# The imputed sample set is identical on every chromosome, so one VCF is enough.
# scripts/build_sample_membership_table.py reads this list for its glimpse_imputed column.
rule get_imputed_samples:
    input: f"{out_path}/glimpse/{autosomal_chroms[0]}_{config['name']}.imputed.vcf.gz"
    output: f"{out_path}/glimpse/imputed_samples_{config['name']}.txt"
    shell:
        """
        bcftools query -l {input} > {output}
        """

rule glimpse_phase:
    input: f"{out_path}/glimpse/{{chrom}}_{config['name']}.imputed.vcf.gz"
    output: f"{out_path}/glimpse/{{chrom}}_{config['name']}.phased.vcf.gz"
    container: "glimpse.sif"
    shell:
        """
        cd /mnt/scratch/rodrigmu/marmoset-analyses
        GLIMPSE_sample_v1.1.1 --input {input} --solve --output {output}
        bcftools index -f {output}
        """

rule get_imputed_test_individual_vcf:
    input: imputed_vcf = f"{out_path}/glimpse/{{chrom}}_{config['name']}.imputed.vcf.gz", variable_sites = f"{out_path}/glimpse/{{chrom}}_{config['name']}.variable-sites.tsv.gz" 
    output: f"{out_path}/glimpse/{{chrom}}_{{individual}}_{config['name']}.test_ind.vcf.gz"
    shell:
        """
        bcftools view -s {wildcards.individual} -T {input.variable_sites} -Oz -o {output} {input.imputed_vcf}
        bcftools index -f {output}
        """

rule get_test_individual_validation_vcf:
    input: ref_panel_vcf = f"{out_path}/eagle/{{chrom}}_{config['name']}_highcov-notchimeric.phased.vcf.gz", variable_sites = f"{out_path}/glimpse/{{chrom}}_{config['name']}.variable-sites.tsv.gz"
    output: f"{out_path}/glimpse/{{chrom}}_{config['name']}.test_ind_{{individual}}_validation.vcf.gz"
    shell:
        """
        bcftools view -s {wildcards.individual} -T {input.variable_sites} -Oz -o {output} {input.ref_panel_vcf}
        bcftools index -f {output}
        """

rule glimpse_concordance:
    input: imputed_test_vcf = f"{out_path}/glimpse/{{chrom}}_{{individual}}_{config['name']}.test_ind.vcf.gz", ref_test_vcf = f"{out_path}/glimpse/{{chrom}}_{config['name']}.test_ind_{{individual}}_validation.vcf.gz", ref_panel_vcf = f"{out_path}/eagle/{{chrom}}_{config['name']}_highcov-notchimeric.phased.vcf.gz"
    params: input_fname = f"{out_path}/glimpse/{{chrom}}_{config['name']}.concordance.txt", out_root = f"{out_path}/glimpse/concordance/{{individual}}_{{chrom}}_{config['name']}"
    output: outfile = f"{out_path}/glimpse/concordance/{{individual}}_{{chrom}}_{config['name']}.rsquare.grp.txt.gz"
    container: "glimpse.sif"
    resources:
        threads = 4
    shell:
        """
        cd /mnt/scratch/rodrigmu/marmoset-analyses
        echo "{wildcards.chrom} {input.ref_panel_vcf} {input.ref_test_vcf} {input.imputed_test_vcf}" > {params.input_fname}
        GLIMPSE_concordance_v1.1.1 --input {params.input_fname} --minDP 8 --output {params.out_root} --minPROB 0.9999 --bins 0.00000 0.00100 0.00200 0.00500 0.01000 0.05000 0.10000 0.20000 0.50000 --af-tag AF --thread {resources.threads}
        """

rule plot_glimpse_concordance:
    input: f"{out_path}/glimpse/concordance/{{individual}}_{{chrom}}_{config['name']}.rsquare.grp.txt.gz"
    output: f"{out_path}/glimpse/concordance/{{individual}}_{{chrom}}_{config['name']}.rsquare.grp.pdf"
    shell:
        """
        python scripts/plot_glimpse_concordance.py -i {input} -o {output}
        """

def get_concordance_plot_outputs(wildcards):
    checkpoints.wait_for_test_individuals.get()
    test_individuals = pl.read_csv("output/refpanel/imputation_test_samples.txt", has_header=False, separator="\t")["column_1"].to_list()
    return [f"{out_path}/glimpse/concordance/{individual}_{chrom}_{config['name']}.rsquare.grp.pdf" for individual in test_individuals for chrom in autosomal_chroms[0:5]]

rule concordance_plots:
    input: get_concordance_plot_outputs
    output: touch("output/glimpse/concordance_plots.done")