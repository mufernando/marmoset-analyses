import polars as pl
import subprocess
import re

path_to_fasta = "data/ref/calJac4.fa"
input_vcf = config['vcf_path']
outpath = config['processing_path']
quantile_fields = ["DP", "ExcessHet"]
basic_site_filters_exp = "((vc.isSNP() && ((vc.hasAttribute('ReadPosRankSum') && vc.getAttribute('ReadPosRankSum') < -8.0) || (vc.hasAttribute('QD') && vc.getAttribute('QD') < 2.0) || (vc.hasAttribute('FS') && vc.getAttribute('FS') > 60.0) || (vc.hasAttribute('SOR') && vc.getAttribute('SOR') > 3.0) || (vc.hasAttribute('MQ') && vc.getAttribute('MQ') < 40.0) || (vc.hasAttribute('MQRankSum') && vc.getAttribute('MQRankSum') < -12.5))) || (vc.isIndel() || vc.isMixed()) && ((vc.hasAttribute('ReadPosRankSum') && vc.getAttribute('ReadPosRankSum') < -20.0) || (vc.hasAttribute('QD') && vc.getAttribute('QD') < 1.0) || (vc.hasAttribute('FS') && vc.getAttribute('FS') > 200.0) || (vc.hasAttribute('SOR') && vc.getAttribute('SOR') > 10.0) || (vc.hasAttribute('MQ') && vc.getAttribute('MQ') < 30.0) || (vc.hasAttribute('MQRankSum') && vc.getAttribute('MQRankSum') < -15.0)))"
samples_to_exclude = ["MCC06621", "MCC06735", "MCC06730", "MCC05454", "MCC10181", "MCC05574", "MCC10509", "MCC06628", "MCC05581", "MCC06606", "MCC12291", "MCC10155", "MCC10182", "MCC05513", "MCC10168", "MCC05506", "MCC10180", "PD_0287", "PD_0002", "PD_0010", "PD_0283", "PD_0117", "PD_0162", "PD_0282", "PD_0309", "PD_0281", "Mrm048", "Mrm198"]

fasta_dict_out = [path_to_fasta.replace(".fa", ".dict")]
samples_to_exclude_out = [f"{outpath}/samples_to_exclude.args"]
quantile_out = [f"{outpath}/info_quantiles.csv"]
input_vcf_prefix = input_vcf.split("/")[-1].split(".")[0]
vcf_outs = [f"{outpath}/{input_vcf_prefix}.hardFiltered.filteredAB.genotypeMasked.siteFiltered.subsetSamples.vcf.gz", f"{outpath}/{input_vcf_prefix}.hardFiltered.genotypeMasked.siteFiltered.subsetSamples.vcf.gz"]
persample_counts_out = [f"{outpath}/persample-counts_{input_vcf_prefix}.hardFiltered.filteredAB.genotypeMasked.siteFiltered.subsetSamples.tsv" ]
vaf_out = [f"{outpath}/vaf_metrics.tsv"]

# Add this to your config variables at the top
chunks_per_chrom = 4  # Adjust this number as needed

rule all:
    input: quantile_out, samples_to_exclude_out, fasta_dict_out, vcf_outs, vaf_out, persample_counts_out

rule fasta_dict:
    input: path_to_fasta
    output: fasta_dict_out[0]
    run:
        shell(f"picard CreateSequenceDictionary R={input} O={output}")

rule index_vcf:
    input: f"{{path}}.vcf.gz"
    output: f"{{path}}.vcf.gz.csi"
    run:
        shell(f"bcftools index {input}")

rule get_samples_to_exclude:
    output: f"{outpath}/samples_to_exclude.args"
    run:
        with open(output[0], "w") as f:
            for sample in samples_to_exclude:
                f.write(f"{sample}\n")

rule get_info_quantiles:
    input:
        vcf = input_vcf
    params:
        info_fields = ",".join(quantile_fields)
    output:
        f"{outpath}/info_quantiles.csv"
    run:
        format_str = '\t'.join([f'%INFO/{field}' for field in params.info_fields.split(',')])
        
        shell(f"""
            bcftools query -f '{format_str}\n' {input.vcf} | \
            Rscript -e '
                data <- read.table("stdin", header=F, sep="\t")
                names(data) <- strsplit("{params.info_fields}", ",")[[1]]
                q <- lapply(data, function(x) quantile(x, probs=c(0,0.01,0.025,0.25,0.5,0.75,0.975,0.99,1), na.rm=TRUE))
                df <- do.call(rbind, q)
                write.csv(df, "{output}")
            '
        """)

rule get_chroms:
    input:
        vcf = input_vcf
    output:
        f"{outpath}/chroms_with_chunks.txt"
    run:
        import re
        with open(output[0], 'w') as out_f:
            # Run bcftools and capture output
            header = subprocess.check_output(f"bcftools view -h {input.vcf}", shell=True).decode()
            
            # Process each line
            for line in header.split('\n'):
                match = re.search(r'^##contig=<ID=([^,]+),length=(\d+)', line)
                if match:
                    chrom = match.group(1)
                    length = int(match.group(2))
                    if len(chrom) <= 5:
                        chunk_size = length // chunks_per_chrom
                        for i in range(chunks_per_chrom):
                            start = i * chunk_size + 1
                            end = length if i == chunks_per_chrom - 1 else (i + 1) * chunk_size
                            out_f.write(f"{chrom}\t{start}\t{end}\n")

checkpoint wait_for_chroms:
    input: f"{outpath}/chroms_with_chunks.txt"
    output: touch(f"{outpath}/.checked_chroms.touch")

rule scatter_vcf:
    input:
        vcf = input_vcf,
        chroms = f"{outpath}/chroms_with_chunks.txt"
    output:
        temp(f"{outpath}/scattered.{{chrom}}.{{chunk}}.bcf")
    run:
        shell(f"bcftools view -Ob -r {wildcards.chrom}:{wildcards.chunk} {input.vcf} > {output}")

rule remove_samples:
    input: f"{outpath}/scattered.{{chrom}}.{{chunk}}.bcf", f"{outpath}/samples_to_exclude.args"
    output: temp(f"{outpath}/subsetSamples.scattered.{{chrom}}.{{chunk}}.vcf.gz")
    wildcard_constraints:
        chunk = "\d+-\d+"
    run:
        shell(f"bcftools view -S ^{input[1]} --force-samples -Oz -o {output} {input[0]}")

rule site_level_filters:
    input: f"{outpath}/subsetSamples.scattered.{{chrom}}.{{chunk}}.vcf.gz", f"{outpath}/info_quantiles.csv", path_to_fasta, fasta_dict_out
    output: temp(f"{outpath}/siteFiltered.subsetSamples.scattered.{{chrom}}.{{chunk}}.vcf.gz")
    wildcard_constraints:
        chunk = "\d+-\d+"
    run:
        df = pl.read_csv(input[1])
        dp_lower = df.filter(pl.col("")=="DP").select("1%").item()
        dp_upper = df.filter(pl.col("")=="DP").select("99%").item()
        dp_expression = f"vc.hasAttribute('DP') && (DP > {dp_upper} || DP < {dp_lower})"
        excesshet_upper = df.filter(pl.col("")=="ExcessHet").select("99%").item()
        excesshet_expression = f"vc.hasAttribute('ExcessHet') && ExcessHet > {excesshet_upper}"
        shell(f"gatk IndexFeatureFile -I {input[0]}")
        shell(f"gatk VariantFiltration -R {input[2]} -V {input[0]} --filter-expression \"{basic_site_filters_exp}\" --filter-name Basic --filter-expression \"{dp_expression}\" --filter-name ExtremeDP --filter-expression \"{excesshet_expression}\" --filter-name ExtremeExcessHet -O {output}")

rule mask_genotypes:
    input: f"{outpath}/siteFiltered.subsetSamples.scattered.{{chrom}}.{{chunk}}.vcf.gz", path_to_fasta, fasta_dict_out
    output: temp(f"{outpath}/genotypeMasked.siteFiltered.subsetSamples.scattered.{{chrom}}.{{chunk}}.vcf.gz")
    wildcard_constraints:
        chunk = "\d+-\d+"
    run:
        shell("gatk VariantFiltration -R {input[1]} -V {input[0]} --set-filtered-genotype-to-no-call -G-filter-name GQ-LT20 -G-filter \"GQ < 20\" -G-filter-name DP-LT5 -G-filter \"DP < 5\" -O {output}")

rule get_individual_vaf_metrics:
    input: f"{outpath}/genotypeMasked.siteFiltered.subsetSamples.scattered.{{chrom}}.{{chunk}}.vcf.gz"
    output: f"{outpath}/vaf_metrics.scattered.{{chrom}}.{{chunk}}.tsv"
    wildcard_constraints:
        chunk = "\d+-\d+"
    run:
        shell("python scripts/get_vaf_metrics.py {input} {output} --chrom {wildcards.chrom}_{wildcards.chunk}")

def aggregate_vaf_metrics(wildcards):
    checkpoints.wait_for_chroms.get()
    chunks_df = pl.read_csv(f"{outpath}/chroms_with_chunks.txt", 
                    has_header=False, 
                    separator="\t",
                    new_columns=["chrom", "start", "end"])
    return [f"{outpath}/vaf_metrics.scattered.{row['chrom']}.{row['start']}-{row['end']}.tsv" 
            for row in chunks_df.iter_rows(named=True)]

rule merge_vaf_metrics:
    input: aggregate_vaf_metrics
    output: f"{outpath}/vaf_metrics.tsv"
    run:
        all_df = pl.concat([pl.read_csv(f, separator="\t", has_header=True) for f in input])
        vaf_sum = all_df.group_by("sample", "filtering").agg(
            *[pl.sum(col_name).alias(f"{col_name}") for col_name in all_df.columns if col_name not in ["sample", "filtering", "chrom"]]
        )
        vaf_sum.write_csv(output[0])

rule annotate_with_ab:
    input: f"{outpath}/genotypeMasked.siteFiltered.subsetSamples.scattered.{{chrom}}.{{chunk}}.vcf.gz"
    output: temp(f"{outpath}/filteredAB.genotypeMasked.siteFiltered.subsetSamples.scattered.{{chrom}}.{{chunk}}.vcf.gz")
    params:
        fail_threshold = 20
    wildcard_constraints:
        chunk = "\d+-\d+"
    run:
        shell("python3 scripts/annotate_with_ab.py {input} {output} --fail_threshold {params.fail_threshold}")

rule hard_filter:
    input: f"{outpath}/{{prefix}}.{{chrom}}.{{chunk}}.vcf.gz"
    output: temp(f"{outpath}/hardFiltered.{{prefix}}.{{chrom}}.{{chunk}}.vcf.gz")
    wildcard_constraints:
        chunk = "\d+-\d+"
    run:
        shell(f"gatk IndexFeatureFile -I {input}")
        shell(f"gatk SelectVariants -V {input} --exclude-filtered --exclude-non-variants --remove-unused-alternates -O {output}")

def aggregate_chunked_inputs(wildcards, ext="vcf.gz"):
    checkpoints.wait_for_chroms.get()
    chunks_df = pl.read_csv(f"{outpath}/chroms_with_chunks.txt", 
                    has_header=False, 
                    separator="\t",
                    new_columns=["chrom", "start", "end"])
    return [f"{outpath}/{wildcards.prefix}.scattered.{row['chrom']}.{row['start']}-{row['end']}.{ext}" 
            for row in chunks_df.iter_rows(named=True)]

rule gather_vcfs:
    input: aggregate_chunked_inputs
    output: f"{outpath}/{input_vcf_prefix}.{{prefix}}.vcf.gz"
    run:
        shell(f"bcftools concat -Ob -o {output} {input}")
        shell(f"bcftools index {output}")


## QC

rule bcftools_stats:
    input: f"{outpath}/hardFiltered.{{prefix}}.{{chrom}}.{{chunk}}.vcf.gz", f"{outpath}/hardFiltered.{{prefix}}.{{chrom}}.{{chunk}}.vcf.gz.csi"
    output: temp(f"{outpath}/hardFiltered.{{prefix}}.{{chrom}}.{{chunk}}.vchk")
    run:
        shell("bcftools stats -s- {input[0]} > {output}")

def extract_chrom_start_end(filename):
    pattern = r".+scattered\.(?P<chrom>.+)\.(?P<start>\d+)-(?P<end>\d+)\..+"
    match = re.search(pattern, filename)
    return match.group("chrom"), match.group("start"), match.group("end")

rule concat_persample_stats:
    input: lambda wildcards: aggregate_chunked_inputs(wildcards, ext="vchk")
    output: f"{outpath}/persample-counts_{input_vcf_prefix}.{{prefix}}.tsv"
    run:
        for vchk_file in input:
            chrom, start, end = extract_chrom_start_end(vchk_file)
            shell(f"grep '^PSC' {vchk_file} | cut -f3- | sed \"s/\\$/\t{chrom}\t{start}\t{end}/\" >> {output[0]}")