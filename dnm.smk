import polars as pl
import sys

# caution: path[0] is reserved for script path (or '' in REPL)
sys.path.insert(1, './scripts')
from workflow_support import *

import re

def parse_bcfstats(file_path):
    snp_count = 0
    substitution_counts = {}

    with open(file_path, 'r') as file:
        for line in file:
            # Extract number of SNPs
            if line.startswith("SN") and "number of SNPs" in line:
                snp_count = int(re.search(r'number of SNPs:\s+(\d+)', line).group(1))
            
            # Extract substitution counts
            if line.startswith("ST"):
                parts = line.split()
                if len(parts) == 4:
                    substitution_type = parts[2]
                    count = int(parts[3])
                    substitution_counts[substitution_type] = count

    return snp_count, substitution_counts

out_path = "output"
samples_path = "data/meta/samples_bcram_gvcf.tsv"
validated_trios_path = "output/pedigrees/validated_trios.tsv"
path_to_chrom_sizes = "data/ref/calJac4.chrom.sizes"
path_to_ref = "data/ref/calJac4.fa"

# Read data/meta/samples_bcram_gvcf.tsv
samples = pl.read_csv(samples_path, separator="\t")
# Ensuring no dup MCC ids
assert samples["mcc_id"].unique().shape[0] == samples["mcc_id"].shape[0]
# only looking at samples with bcrams
samples = samples.filter(pl.col("bcram_path").is_not_null())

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


trios = pl.read_csv(validated_trios_path, separator="\t")

out_coverages = [f"{out_path}/dnms/callable/{proband}_10.callable.coverage" for proband in trios["mcc_id"]]

filters = ["all", "cluster", "cluster-callable", "cluster-callable-mappable", "cluster-callable-mappable-het", "cluster-callable-mappable-het-vaf", "cluster-callable-mappable-het-vaf-ad", "cluster-callable-mappable-het-vaf-ad-mac"]
methods = ["fdng", "dng", "dnm2", "naive"]
probs = ["20", "40", "60", "80", "99"]

out_valid = [f"{out_path}/dnms/MCC05653_child-validation_{config['name']}_{method}_{f}_{prob}" for method in methods for f in filters for prob in probs]
out_valid = []
# for some reason MCC05653 is not in the trios anymore

out_dnms = [f"{out_path}/dnms/dnms_{proband}_{config['name']}.{method}.{f}.vcf.gz" for proband in trios["mcc_id"] for method in ["dnm2", "dng", "fdng"] for f in ["cluster-callable-mappable-het-vaf-ad-mac"]]

out_phased = [f"{out_path}/dnms/phased_dnms_{proband}_{config['name']}.{method}.{f}.tsv" for proband in trios["mcc_id"] for method in ["fdng", "dng"] for f in ["cluster-callable-mappable-het-vaf-ad-mac"]]

rule all:
    input:
        out_coverages, out_phased ,out_valid, out_dnms, 

################################################################################
##### GET HIGH MAC SNPs FROM COHORT-LEVEL UNFILTERED BCFs 
################################################################################

rule extract_high_mac_snps:
    input:
        f"{out_path}/vcfs/{{chrom}}_{config['name']}.unfiltered.bcf"
    output:
        f"{out_path}/high_mac_snps/{{chrom}}_{config['name']}.mac_7.bed.gz"
    params:
        min_mac = 7
    shell:
        """
        bcftools view -i 'MAC>{params.min_mac}' {input} | \
        bcftools query -f '%CHROM\t%POS0\t%END\n' | \
        bgzip > {output}
        """

rule concat_sort_high_mac_snps:
    input:
        expand(f"{out_path}/high_mac_snps/{{chrom}}_{config['name']}.mac_7.bed.gz", chrom=autosomal_chroms)
    output:
        f"{out_path}/high_mac_snps/{config['name']}.mac_7.sorted.bed.gz"
    shell:
        """
        zcat {input} | \
        sort -k1,1 -k2,2n | \
        bgzip > {output}
        """

################################################################################
##### GET CALLABILITY MASK FOR EACH TRIO
################################################################################


def get_trio_callability_beds(proband_id):
    beds = []
    trio_row = trios.filter(pl.col("mcc_id")==proband_id)
    #print(trio_row)
    assert trio_row.shape[0] == 1
    for mcc_id in trio_row.select(["mcc_id","sire","dam"]):
        beds.append(f"{out_path}/callable/gvcf/{mcc_id[0]}_10.callable.bed")
    return beds

rule trio_callable:
    input: lambda wildcards: get_trio_callability_beds(wildcards.proband)
    output: f"{out_path}/dnms/callable/{{proband}}_10.callable.bed.gz"
    wildcard_constraints:
        proband="MCC[0-9]+"
    params:
        num_cov_genomes=2 # need to cover all genomes (greater than 2; out of three beds)
    run:
        out_bed = f"{out_path}/dnms/callable/{wildcards.proband}_10.callable.bed"
        in_files_str = " ".join(input)
        shell("bedtools multiinter -i {in_files_str} | awk 'BEGIN {{OFS=\"\\t\"}} $4 > {params.num_cov_genomes} {{print $1, $2, $3, $4}}' > {out_bed}")
        shell(f"gzip {out_bed}")

rule chroms_bed:
    input: "data/ref/calJac4.chrom.sizes"
    output: "data/ref/calJac4.chrom.sizes.bed"
    shell:
        "awk '{{print $1 \"\\t0\\t\" $2}}' {input} > {output}"

rule callable_coverage:
    input: "data/ref/calJac4.chrom.sizes.bed", f"{out_path}/dnms/callable/{{proband}}_10.callable.bed.gz"
    output: f"{out_path}/dnms/callable/{{proband}}_10.callable.coverage"
    run:
        shell(f"bedtools coverage -a {input[0]} -b {input[1]} > {output[0]}")

################################################################################
##### CALLING DNMS
################################################################################

def get_trio_bams(proband_id):
    bams = []
    trio_row = trios.filter(pl.col("mcc_id")==proband_id)
    assert trio_row.shape[0] == 1
    for mcc_id in trio_row.select(["mcc_id","sire","dam"]):
        bams.append(samples.filter(pl.col("mcc_id")==mcc_id)["bcram_path"][0])
    return bams

rule bcf_mpileup:
    input: lambda wildcards: get_trio_bams(wildcards.proband)
    output: temp(f"{out_path}/dnms/{{proband}}_{{chrom}}_{config['name']}.mpileup")
    wildcard_constraints:
        chrom="chr[0-9]+|chr[XY]",
        proband="MCC[0-9]+"
    run:
        shell(f"bcftools mpileup -h 100 --indel-bias 0.75 -r {wildcards.chrom} -a AD,QS,SP -f {path_to_ref} -Ou -o {output[0]} {input[0]} {input[1]} {input[2]}") # I want to err on the side of calling more indels to make sure SNP DNMs are real downstream

rule bcf_call:
    input: f"{out_path}/dnms/{{proband}}_{{chrom}}_{config['name']}.mpileup"
    output: temp(f"{out_path}/dnms/{{proband}}_{{chrom}}_{config['name']}.raw.bcf")
    run:
        tmp_vcf_samples = f"{out_path}/dnms/{wildcards.proband}_{wildcards.chrom}_{config['name']}_vcf.samples"
        tmp_samples = f"{out_path}/dnms/{wildcards.proband}_{wildcards.chrom}_{config['name']}.samples"
        tmp_bcf = f"{out_path}/dnms/{wildcards.proband}_{wildcards.chrom}_{config['name']}.tmp.reheaded.bcf"
        samples_with_discordant_names = f"{out_path}/dnms/{config['name']}.samples_with_discordant_names"
        trio = trios.filter(pl.col("mcc_id") == wildcards.proband)[["mcc_id", "sire", "dam"]].to_dicts()[0]
        shell(f"bcftools call -V indels -mv -Ou -o {output[0]} {input[0]}")
        shell(f"bcftools query -l {output[0]} > {tmp_vcf_samples}")
        samples_in_vcf = []
        with open(tmp_vcf_samples, 'r') as f:
            for line in f:
                samples_in_vcf.append(line.strip())
        assert len(samples_in_vcf) == 3
        if set([trio['mcc_id'], trio['sire'], trio['dam']]) != set(samples_in_vcf):
            with open(samples_with_discordant_names, 'a') as f:
                print(f"{trio['mcc_id']}\t{trio['sire']}\t{trio['dam']}\t{samples_in_vcf}", file=f)
            print(f"Samples in VCF: {samples_in_vcf}")
            print(f"Samples in trio: {trio['mcc_id']}, {trio['sire']}, {trio['dam']}")
            shell(f"echo '{trio['mcc_id']}' > {tmp_samples}")
            shell(f"echo '{trio['sire']}' >> {tmp_samples}")
            shell(f"echo '{trio['dam']}' >> {tmp_samples}")
            shell(f"bcftools reheader -s {tmp_samples} {output[0]} -o {tmp_bcf}")
            shell(f"mv {tmp_bcf} {output[0]}")
        shell(f"rm -f {tmp_vcf_samples} {tmp_samples} {tmp_bcf}")


rule bcf_filter:
    input: f"{out_path}/dnms/{{proband}}_{{chrom}}_{config['name']}.raw.bcf", f"{out_path}/dnms/callable/{{proband}}_10.callable.bed.gz"
    output: temp(f"{out_path}/dnms/callset_{{proband}}_{{chrom}}_{config['name']}.filtered.vcf.gz")
    wildcard_constraints:
        proband="MCC[0-9]+",
        chrom="chr[0-9]+|chr[XY]"
    run:
        tmp_filtered1 = f"{out_path}/dnms/{wildcards.proband}_{wildcards.chrom}_{config['name']}.tmp.filtered1.bcf"
        tmp_filtered2 = f"{out_path}/dnms/{wildcards.proband}_{wildcards.chrom}_{config['name']}.tmp.filtered2.vcf.gz"
        shell(f"bcftools filter -e \"QUAL/DP < 2 || MQ < 30 || MQBZ < -3 || RPBZ < -3 || RPBZ > 3 || FORMAT/SP > 32 || SCBZ > 3\" -Ou -o {tmp_filtered1} {input[0]}")# default from https://www.htslib.org/workflow/filter.html
        shell(f"bcftools view -m2 -M2 {tmp_filtered1} -Ou -o {tmp_filtered2}")
        shell(f"bcftools +fill-tags {tmp_filtered2} -Oz -o {output[0]} -- -t FORMAT/VAF")
        shell(f"rm -f {tmp_filtered1} {tmp_filtered2}")

rule bcf_dnm:
    input: f"{out_path}/dnms/callset_{{proband}}_{{chrom}}_{config['name']}.filtered.vcf.gz", f"{out_path}/dnms/callable/{{proband}}_10.callable.bed.gz", "data/ref/calJac4.mappable.bed", f"{out_path}/high_mac_snps/{config['name']}.mac_7.sorted.bed.gz"
    output: f"{out_path}/dnms/dnms_{{proband}}_{{chrom}}_{config['name']}.{{method}}.all.vcf.gz", f"{out_path}/dnms/dnms_{{proband}}_{{chrom}}_{config['name']}.{{method}}.cluster.vcf.gz", f"{out_path}/dnms/dnms_{{proband}}_{{chrom}}_{config['name']}.{{method}}.cluster-callable.vcf.gz", f"{out_path}/dnms/dnms_{{proband}}_{{chrom}}_{config['name']}.{{method}}.cluster-callable-mappable.vcf.gz", f"{out_path}/dnms/dnms_{{proband}}_{{chrom}}_{config['name']}.{{method}}.cluster-callable-mappable-het.vcf.gz", f"{out_path}/dnms/dnms_{{proband}}_{{chrom}}_{config['name']}.{{method}}.cluster-callable-mappable-het-vaf.vcf.gz", f"{out_path}/dnms/dnms_{{proband}}_{{chrom}}_{config['name']}.{{method}}.cluster-callable-mappable-het-vaf-ad.vcf.gz", f"{out_path}/dnms/dnms_{{proband}}_{{chrom}}_{config['name']}.{{method}}.cluster-callable-mappable-het-vaf-ad-mac.vcf.gz"
    params: distance=20
    wildcard_constraints:
        method = "(?:dng|dnm2|naive|fdng)",
        chrom="chr[0-9]+|chr[XY]",
        proband="MCC[0-9]+"
    run:
        trio = trios.filter(pl.col("mcc_id") == wildcards.proband)[["mcc_id", "sire", "dam"]].to_dicts()[0]
        proband_file = f"{out_path}/dnms/{wildcards.proband}_{wildcards.chrom}_proband_{config['name']}.smp" # bcftools filter need a file with sample names (or by index, but vcfs are not ordered grr)
        shell(f"echo '{trio['mcc_id']}' > {proband_file}")
        if wildcards.method == "fdng":
            method_str = "--with-pPL --dnm-tag DNM:prob"
        elif wildcards.method == "dng":
            method_str = "--use-DNG --dnm-tag DNM:prob"
        elif wildcards.method == "naive":
            method_str = "--use-NAIVE --dnm-tag DNM:flag"
        else:
            method_str = "--dnm-tag DNM:prob"
        tmp_dnm = f"{out_path}/dnms/dnms_{wildcards.proband}_{wildcards.chrom}_{config['name']}.{wildcards.method}.tmp.bcf"
        tmp2_dnm = f"{out_path}/dnms/dnms_{wildcards.proband}_{wildcards.chrom}_{config['name']}.{wildcards.method}.tmp2.bcf"
        # 0. call DNMs; just some minor filtering removing SNPs with no DNMs or super low DNM probability
        shell(f"bcftools +trio-dnm2 -p {trio['mcc_id']},{trio['sire']},{trio['dam']} {method_str} -Ou -o {tmp_dnm} {input[0]}")
        shell(f"bcftools view -e 'FORMAT/DNM[0]=\".\"' -Ou -o {tmp2_dnm} {tmp_dnm}")
        shell(f"bcftools view -e \"FORMAT/DNM[@{proband_file}] < 0.05\" -Oz -o {output[0]} {tmp2_dnm}")
        # 1. remove clusters
        shell(f"python scripts/discard_snp_clusters.py {output[0]} {output[1]} --distance {params.distance}")
        # 2. remove SNPs within low callability regions
        tmp3_dnm = f"{out_path}/dnms/dnms_{wildcards.proband}_{wildcards.chrom}_{config['name']}.{wildcards.method}.tmp3.vcf"
        shell(f"bedtools intersect -a {output[1]} -b {input[1]} -header -wa -u > {tmp3_dnm}")
        shell(f"gzip -c {tmp3_dnm} > {output[2]}")
        # 3. remove SNPs within low mappability regions
        tmp4_dnm = f"{out_path}/dnms/dnms_{wildcards.proband}_{wildcards.chrom}_{config['name']}.{wildcards.method}.tmp4.vcf"
        shell(f"bedtools intersect -a {output[2]} -b {input[2]} -header -wa -u > {tmp4_dnm}")
        shell(f"gzip -c {tmp4_dnm} > {output[3]}")
        # 5. remove SNPs that are not HET in the proband
        shell(f"bcftools view -e \"GT[@{proband_file}]!='RA'\" -Oz -o {output[4]} {output[3]}")
        # 4. remove SNPs with low VAF
        if wildcards.method == "naive": # for some stupid reason bcftools trio-dnm2 changes the VAF to percent when not using naive
            vaf_lower_thresh = 0.3
            vaf_upper_thresh = 0.7
        else:
            vaf_lower_thresh = 30
            vaf_upper_thresh = 70
        shell(f"bcftools view -e \"FORMAT/VAF[@{proband_file}]<{vaf_lower_thresh} || FORMAT/VAF[@{proband_file}]>{vaf_upper_thresh}\" -Oz -o {output[5]} {output[4]}")
        # 6. remove SNPs where min AD in parents is more than 1
        shell(f"bcftools view -e \"min(FMT/AD[1:*]) > 1 || min(FMT/AD[2:*]) > 1\" -Oz -o {output[6]} {output[5]}")
        # 6. remove SNPs with high MAC (now the last filter)
        tmp6_dnm = f"{out_path}/dnms/dnms_{wildcards.proband}_{wildcards.chrom}_{config['name']}.{wildcards.method}.tmp6.vcf"
        shell(f"bedtools subtract -a {output[6]} -b {input[3]} -header -wa -u > {tmp6_dnm}")
        shell(f"gzip -c {tmp6_dnm} > {output[7]}")
        # Remove all tmp files
        shell(f"rm -f {tmp_dnm} {tmp2_dnm} {tmp3_dnm} {tmp4_dnm} {tmp6_dnm}")

rule aggregate_bcf_dnms:
    input:
        [f"{out_path}/dnms/dnms_{{proband}}_{chrom}_{config['name']}.{{method}}.{{filter}}.vcf.gz" for chrom in autosomal_chroms]
    output:
        f"{out_path}/dnms/dnms_{{proband}}_{config['name']}.{{method}}.{{filter}}.vcf.gz"
    wildcard_constraints:
        method = "(?:dng|dnm2|naive|fdng)",
        filter= "(?:[a-zA-Z-]+)"
    run:
        input_str = " ".join(input)
        shell(f"bcftools concat -Ov -o {output[0]} {input_str}")
        shell(f"bcftools index -f {output[0]}")

################################################################################
##### PHASING DNMS
################################################################################

rule phase_dnms:
    input: f"{out_path}/dnms/dnms_{{proband}}_{{chrom}}_{config['name']}.{{method}}.{{filter}}.vcf.gz"
    output: temp(f"{out_path}/dnms/phased_dnms_{{proband}}_{{chrom}}_{config['name']}.{{method}}.{{filter}}.tsv")
    wildcard_constraints:
        method = "(?:dng|dnm2|naive|fdng)",
        filter= "(?:[a-zA-Z-]+)"
    run:
        trio = trios.filter(pl.col("mcc_id") == wildcards.proband)[["mcc_id", "sire", "dam"]].to_dicts()[0]
        trio_str = f"{trio['mcc_id']}|{trio['sire']}|{trio['dam']}"
        trio_bams = get_trio_bams(wildcards.proband)
        tmp_query = f"{out_path}/dnms/tmp_query_{wildcards.proband}_{wildcards.chrom}_{wildcards.method}_{wildcards.filter}.tsv"
        shell(f"bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' {input[0]} > {tmp_query}")
        if os.stat(tmp_query).st_size == 0:
            # If the file is empty, create an empty output file
            shell(f"touch {output[0]}")
        else:
            df = pl.read_csv(tmp_query, separator="\t", new_columns=["chrom","pos","ref","alt"])
            vcf_path = f"output/vcfs/{wildcards.chrom}_{config['name']}.vcf.gz"
            df = df.with_columns(
                id=pl.lit(wildcards.proband),
                vcfs=pl.lit(f"{vcf_path}|{vcf_path}|{vcf_path}"),
                vcf_ids=pl.lit(f"{trio_str}"),
                cram=pl.lit(f"{trio_bams[0]}")
            )
            tmp_pmd_file = f"{out_path}/dnms/pmd_{wildcards.proband}_{wildcards.chrom}_{wildcards.method}_{wildcards.filter}.tsv"
            df.write_csv(tmp_pmd_file, separator="\t")
            shell(f"python scripts/phase_my_denovos.py -dnmfile {tmp_pmd_file} -outfile {output[0]}")
            shell(f"rm -f {tmp_pmd_file}")
        shell(f"rm -f {tmp_query}")

rule aggregate_phased_dnms:
    input:
        [f"{out_path}/dnms/phased_dnms_{{proband}}_{chrom}_{config['name']}.{{method}}.{{filter}}.tsv" for chrom in autosomal_chroms]
    output:
        f"{out_path}/dnms/phased_dnms_{{proband}}_{config['name']}.{{method}}.{{filter}}.tsv"
    run:
        shell(f"cat {input[0]} > {output[0]}")
        for file in input[1:]:
            shell(f"tail -n +2 {file} >> {output[0]}")

################################################################################
##### VALIDATING DNMs with 3rd generation offspring
################################################################################

def get_children_bams(wildacards, proband_id):
    bams = []
    children = trios.filter((pl.col("dam")==proband_id) | (pl.col("sire")==proband_id))
    #print(children["mcc_id"])
    for mcc_id in children["mcc_id"]:
        #print(mcc_id)
        bams.append(samples.filter(pl.col("mcc_id")==mcc_id)["bcram_path"][0])
    #print(bams)
    return bams


rule mpileup_MCC05653_children_SNPs:
    input: lambda wildcards: get_children_bams(wildcards,"MCC05653")
    output: f"{out_path}/dnms/{{chrom}}_MCC05653_children.mpileup"
    run:
        tmp_mpileup = f"{out_path}/dnms/tmp_{wildcards.chrom}_MCC05653_children.mpileup"
        input_str = " ".join(input)
        shell(f"bcftools mpileup -I -h 100 -r {wildcards.chrom} -a AD,QS,SP -f {path_to_ref} -Ou -o {output[0]} {input_str}")#I skip indel -h is less lenient with calls around homopolymers; AD,QS are necessary for DNM calling

rule call_MCC05653_children_SNPs:
    input: f"{out_path}/dnms/{{chrom}}_MCC05653_children.mpileup"
    output: f"{out_path}/dnms/{{chrom}}_MCC05653_children.vcf.gz"
    run:
        tmp_call = f"{out_path}/dnms/tmp_{wildcards.chrom}_MCC05653_children.raw.bcf"
        tmp_filtered = f"{out_path}/dnms/tmp_{wildcards.chrom}_MCC05653_children.filtered.bcf"
        shell(f"bcftools call -mv -Ou -o {tmp_call} {input[0]}")
        shell(f"bcftools filter -e \"QUAL/DP < 2 || MQ < 30 || MQBZ < -3 || RPBZ < -3 || RPBZ > 3 || FORMAT/SP > 32 || SCBZ > 3 || MAC < 1\" -Ou -o {tmp_filtered} {tmp_call}")# default from https://www.htslib.org/workflow/filter.html
        shell(f"bcftools view -m2 -M2 {tmp_filtered} -Ou -o {output[0]}")

rule aggregate_children_SNPs:
    input:
        [f"{out_path}/dnms/{chrom}_MCC05653_children.vcf.gz" for chrom in autosomal_chroms]
    output:
        f"{out_path}/dnms/MCC05653_children_{config['name']}.vcf.gz"
    run:
        input_str = " ".join(input)
        shell(f"bcftools concat -Ov -o {output[0]} {input_str}")
        shell(f"bcftools index -f {output[0]}")

rule isec_MCC05653_dnms_with_children:
    input: f"{out_path}/dnms/dnms_MCC05653_{config['name']}.{{method}}.{{filter}}.vcf.gz", f"{out_path}/dnms/MCC05653_children_{config['name']}.vcf.gz" 
    output: directory(f"{out_path}/dnms/MCC05653_child-validation_{config['name']}_{{method}}_{{filter}}_{{prob}}")
    wildcard_constraints:
        method = "(?:dng|dnm2|naive|fdng)",
        filter= "(?:[a-zA-Z-]+)",
        prob = "(?:20|40|60|80|99)"
    run:
        prob_threshold = int(wildcards.prob)/100
        shell(f"mkdir -p {output[0]}")
        tmp_bcf = f"{out_path}/dnms/MCC05653_child-validation_{config['name']}_{wildcards.method}_{wildcards.filter}_{wildcards.prob}/tmp.bcf"
        shell(f"bcftools filter -i \"FORMAT/DNM[0] >= {prob_threshold}\" -Oz -o {tmp_bcf} {input[0]}")
        shell(f"bcftools index -f {tmp_bcf}")
        shell(f"bcftools isec -p {output[0]} {tmp_bcf} {input[1]}") #Outdir/0000.vcf vai conter os FPs, 0002.vcf vai conter os TPs; calcular FDR FP/(FP+TP)
        shell(f"bcftools stats {output[0]}/0000.vcf > {output[0]}/0000.stats")
        shell(f"bcftools stats {output[0]}/0002.vcf > {output[0]}/0002.stats")
        shell(f"bcftools query -f '%CHROM\t%POS\t%DP\t%MQ\t[%GT\t][%AD\t]\n' {output[0]}/0000.vcf > {output[0]}/fp_metrics.tsv")
        shell(f"bcftools query -f '%CHROM\t%POS\t%DP\t%MQ\t[%GT\t][%AD\t]\n' {output[0]}/0002.vcf > {output[0]}/tp_metrics.tsv")


## Validate DNMs by counting the number of identified DNMs in MCC05653 appear in at least one of their children (they have 7!)
## Also count how many of 11519's DNMs appear in their children (1)
## 11563 1 child
## 11564 1 child
## 11557 1 child

# what proportion of the DNMs are being transmitted?

"""
##### OLD WAY OF CALLING DNMs

## CREATE PED FILES -- ONE PER PROBAND
rule create_ped_file:
    input:
        f"{out_path}/pedigrees/validated_trios.tsv"
    output:
        f"{out_path}/dnms/{{proband}}.ped" 
    run:
        trio = trios.filter(pl.col("mcc_id") == wildcards.proband)[["mcc_id", "sire", "dam"]].to_dicts()[0]
        with open(output[0], 'w') as ped:
            ped.write(f"{trio['mcc_id']} {trio['mcc_id']} {trio['sire']} {trio['dam']} 0 -9\n")

rule call_putative_dnms:
    input:
        f"{out_path}/vcfs/{{chrom}}_{config['name']}.unfiltered.bcf", 
        f"{out_path}/dnms/{{proband}}.ped"
    output:
        f"{out_path}/dnms/{{proband}}_{{chrom}}_{config['name']}.mv.vcf"
    params:
        min_dp=5,min_gq=30,max_mac=2
    run:
        trio = trios.filter(pl.col("mcc_id") == wildcards.proband)[["mcc_id", "sire", "dam"]].to_dicts()[0]
        # bcftools index output/vcfs/chr20_mcc-838.unfiltered.bcf
        tmp_vcf_gz = f"{out_path}/dnms/tmp_{wildcards.proband}_{wildcards.chrom}_{config['name']}.vcf.gz"
        shell(f"bcftools view -s {trio['mcc_id']},{trio['sire']},{trio['dam']} --min-ac=1 --no-update -e \"MAC>{params.max_mac}\" {input[0]} -Oz -o {tmp_vcf_gz}")
        shell(f"gatk IndexFeatureFile -I {tmp_vcf_gz}")
        shell(f"gatk SelectVariants -V {tmp_vcf_gz} -O {output[0]} --mendelian-violation --pedigree {input[1]} --mendelian-violation-qual-threshold {params.min_gq}")
        shell(f"rm {tmp_vcf_gz}")

rule join_chroms:
    input:
        [f"{out_path}/dnms/{{proband}}_{chrom}_{config['name']}.mv.vcf" for chrom in chrom_sizes["chromosome"]]
    output:
        f"{out_path}/dnms/{{proband}}_{config['name']}.mv.vcf"
    wildcard_constraints:
        proband="MCC[0-9]+"
    run:
        vcfs_str = " ".join(input)
        shell(f"bcftools concat -Ov -o {output} {vcfs_str}")

rule filter_dnms:
    input: 
        f"{out_path}/dnms/{{proband}}_{config['name']}.mv.vcf"
    output: f"{out_path}/dnms/dnms_{{proband}}_{config['name']}.MV.removedClusters-VAF-ADparents.vcf.gz", f"{out_path}/dnms/{{proband}}_{config['name']}.filter.log"
    params:
        distance=10
    run:
        trio = trios.filter(pl.col("mcc_id") == wildcards.proband)[["mcc_id", "sire", "dam"]].to_dicts()[0]
        proband_file = f"{out_path}/dnms/{wildcards.proband}_proband_{config['name']}.smp" # bcftools filter need a file with sample names (or by index, but vcfs are not ordered grr)
        dam_file = f"{out_path}/dnms/{wildcards.proband}_dam_{config['name']}.smp"
        sire_file = f"{out_path}/dnms/{wildcards.proband}_sire_{config['name']}.smp"
        shell(f"echo '{trio['mcc_id']}' > {proband_file}")
        shell(f"echo '{trio['dam']}' > {dam_file}")
        shell(f"echo '{trio['sire']}' > {sire_file}")

        tmp_het_vcf = f"{out_path}/dnms/tmp_{wildcards.proband}_{config['name']}.keptHet.vcf"
        tmp_cluster_vcf = f"{out_path}/dnms/tmp_{wildcards.proband}_{config['name']}.removedCluster.keptHet.vcf"

        shell("echo 'Counts before:' > {output[1]}")
        shell(f"bcftools +counts {input[0]} >> {output[1]}")
        # Proband is het, 0.35 < proband VAF < 0.70, Dam/Sire have at most 1 read supporting the alt allele
        shell(f"bcftools view -e \"GT[@{proband_file}]!='RA'\" {input[0]} -Oz -o {tmp_het_vcf}")
        shell("echo 'Counts after SNP Het filtering (excludes MVs in either parent):' >> {output[1]}")
        shell(f"bcftools +counts {tmp_het_vcf} >> {output[1]}")
        shell(f"python scripts/discard_snp_clusters.py {tmp_het_vcf} {tmp_cluster_vcf} --distance {params.distance}")
        shell("echo 'Counts after SNP cluster filtering:' >> {output[1]}")
        shell(f"bcftools +counts {tmp_cluster_vcf} >> {output[1]}")
        tmp_vaf_vcf = f"{out_path}/dnms/tmp_{wildcards.proband}_{config['name']}.filterVAF.removedCluster.keptHet.vcf"
        shell(f"bcftools view -e \"FORMAT/VAF[@{proband_file}]<=0.2\" {tmp_het_vcf} -Oz -o {tmp_vaf_vcf}") # VAF filtering could be too stringent, specially for low depth regions/samples. use binom dist. let's remove this and see if mosaicism is a problem by staring at VAF distributions.
        shell("echo 'Counts after VAF filtering:' >> {output[1]}")
        shell(f"bcftools +counts {tmp_vaf_vcf} >> {output[1]}")
        shell(f"bcftools view -e \"FMT/AD[@{dam_file}:1]>1 | FMT/AD[@{sire_file}:1]>1\" {tmp_vaf_vcf} -Oz -o {output[0]}") # Don says we can keep mosaic mutations; it says something about DNMs in different parts of the development
        shell("echo 'Counts after AD (in parents) filtering:' >> {output[1]}")
        shell(f"bcftools +counts {output[0]} >> {output[1]}")
        shell(f"rm {tmp_cluster_vcf} {tmp_vaf_vcf} {proband_file} {dam_file} {sire_file}")
        shell(f"bcftools index -f {output[0]}")


rule bcfstats:
    input:
        f"{out_path}/dnms/{{proband}}_{config['name']}.filtered.dnm.vcf"
    output:
        f"{out_path}/dnms/stats/{{proband}}_{config['name']}.dnm.stats"
    run:
        shell(f"bcftools stats {input[0]} > {output[0]}")

rule parse_stats:
    input: [f"{out_path}/dnms/stats/{proband}_{config['name']}.dnm.stats" for proband in trios["mcc_id"]]
    output: f"{out_path}/dnms/stats/{config['name']}.dnm.counts"
    run:
        fh = open(output[0], 'w')
        for i, in_stats in enumerate(input):
            snp_count, substitution_counts = parse_bcfstats(in_stats)
            proband = trios["mcc_id"][i]
            if i == 0:
                print("\t".join(["proband", "num_snps"] + list(substitution_counts.keys())), file=fh)
            print("\t".join([proband, str(snp_count)] + [str(substitution_counts[substitution]) for substitution in substitution_counts.keys()]), file=fh)
"""