import polars as pl
import sys
import os
import glob
import tempfile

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
validated_trios_path = "output/mergedpanel/ibis/trios/validated_trios.tsv"
path_to_chrom_sizes = "data/ref/calJac4.chrom.sizes"
path_to_ref = "data/ref/calJac4.fa"
depth_threshold = "20"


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
trios = trios.with_columns(
    pl.concat_str([
        pl.lit("MCC"),
        pl.col("id").cast(pl.String).str.zfill(5)
    ]).alias("mcc_id")
)

samn_trio = pl.DataFrame({"mcc_id": ["SAMN03275524",], "dam": ["SAMN03275526"], "sire": ["SAMN03275525"]})
trios = pl.concat([trios, samn_trio], how="diagonal")
#trios = trios.filter(pl.col("mcc_id").is_in(["MCC02219","MCC11490"]))

################################################################################
##### RUNS: the Illumina cohort (config['name']) and the Ultima
##### Both arms share every downstream rule; they differ only in bcf_call
################################################################################

# mcc_id -> (proband, sire, dam) and mcc_id -> bcram path.
trio_by_proband = {r[0]: tuple(r) for r in trios.select(["mcc_id", "sire", "dam"]).iter_rows()}
bcram_by_id = dict(zip(samples["mcc_id"].to_list(), samples["bcram_path"].to_list()))

ULTIMA_CRAM_DIR = "/home/groups/ConradLab/gscratch/nhp_wgs/ultima/terra/crams"
ULTIMA_RUN = "ultima"

ultima_probands = [
    "MCC05683", "MCC05687", "MCC05695", "MCC05697",
    "MCC12263", "MCC12266", "MCC12375", "MCC12378",
]

# mosdepth --quantize edges for the DNM callability masks.
MOSDEPTH_BINS = "0:5:10:15:" + ":".join(str(i) for i in range(20, 201, 10)) + ":"

# mcc_id -> genome-wide mean depth, per run.
def mean_depth_table(run):
    if run == ULTIMA_RUN:
        return f"{out_path}/mosdepth/ultima/all_summary_ultima.tsv"
    return f"{out_path}/mosdepth/all_summary_{config['name']}.tsv"

runs = [config["name"], ULTIMA_RUN]
if "runs" in config:   # e.g. --config runs=ultima
    runs = [r.strip() for r in str(config["runs"]).split(",")]

def trio_mask_path(proband_id, run):
    """
    Path of a trio's merged callability mask.
    """
    sub = f"{ULTIMA_RUN}/" if run == ULTIMA_RUN else ""
    return f"{out_path}/dnms/callable/{sub}{proband_id}_{depth_threshold}.callable.bed.gz"

################################################################################
##### TRIO DEPTH FLOOR
##### Only calls trios where all three members of the trio have mean depth >= MIN_TRIO_MEAN_DEPTH.
################################################################################

MIN_TRIO_MEAN_DEPTH = 15.0


def _load_mean_depths(run):
    """mcc_id -> genome-wide mean depth of the alignments this run calls from.
    """
    depths = {}
    if run == ULTIMA_RUN:
        path = f"{out_path}/mosdepth/ultima/all_summary_ultima.tsv"
        if not os.path.exists(path):
            return None
        with open(path) as fh:
            for line in fh:                       # chrom, length, bases, mean, min, max, mcc_id
                f = line.rstrip("\n").split("\t")
                if f[0] == "total":
                    depths[f[6]] = float(f[3])
        return depths
    for summary in glob.glob(f"{out_path}/mosdepth/*.mosdepth.summary.txt"):
        with open(summary) as fh:
            for line in fh:                       # chrom, length, bases, mean, min, max
                f = line.split("\t")
                if f[0] == "total":
                    depths[os.path.basename(summary).split(".")[0]] = float(f[3])
                    break
    return depths


_MEAN_DEPTHS = {}
_PROBANDS_FOR_RUN = {}


def probands_for_run(run):
    """Probands this run calls DNMs for, after the trio depth floor.
    """
    if run in _PROBANDS_FOR_RUN:
        return _PROBANDS_FOR_RUN[run]

    candidates = ultima_probands if run == ULTIMA_RUN else trios["mcc_id"].to_list()
    if run not in _MEAN_DEPTHS:
        _MEAN_DEPTHS[run] = _load_mean_depths(run)
    depths = _MEAN_DEPTHS[run]

    if depths is None:
        print(f"[dnm] {run}: no depth table yet, trio depth floor not applied "
              f"({len(candidates)} probands)", file=sys.stderr)
        kept, no_depth = list(candidates), []
    else:
        kept, no_depth = [], []
        for proband_id in candidates:
            members = trio_members(proband_id)
            if any(m not in depths for m in members):
                no_depth.append(proband_id)
                continue
            if min(depths[m] for m in members) >= MIN_TRIO_MEAN_DEPTH:
                kept.append(proband_id)
        print(f"[dnm] {run}: {len(kept)}/{len(candidates)} trios at "
              f"min(mean DP) >= {MIN_TRIO_MEAN_DEPTH}x"
              + (f"; {len(no_depth)} skipped for missing depth: {no_depth}" if no_depth else ""),
              file=sys.stderr)

    _PROBANDS_FOR_RUN[run] = kept
    return kept

def trio_members(proband_id):
    """(proband, sire, dam) for a proband, from the shared validated_trios table."""
    assert proband_id in trio_by_proband, f"{proband_id}: not in validated_trios"
    return list(trio_by_proband[proband_id])

def ultima_cram(mcc_id):
    return f"{ULTIMA_CRAM_DIR}/{mcc_id}.cram"


filters = ["all", "cluster", "cluster-callable", "cluster-callable-mappable", "cluster-callable-mappable-het", "cluster-callable-mappable-het-vaf", "cluster-callable-mappable-het-vaf-ad", "cluster-callable-mappable-het-vaf-ad-mac"]
methods = ["fdng", "dng", "dnm2", "naive"]
probs = ["20", "40", "60", "80", "99"]

def shared_probands():
    """Probands both arms actually call DNMs for, i.e. the trios where an Ultima and an
    Illumina callset can be compared directly. Only these can be coverage-audited."""
    if ULTIMA_RUN not in runs or config["name"] not in runs:
        return []
    illumina = set(probands_for_run(config["name"]))
    return [p for p in probands_for_run(ULTIMA_RUN) if p in illumina]


FINAL_FILTER = "cluster-callable-mappable-het-vaf-ad-mac"
FINAL_METHODS = ["dnm2"] #,"fdng"

# This is old stuff for third generation validation, but we don't have any trios that fit the criteria
out_valid = []

def _per_run(template):
    return [template.format(proband=p, run=r, method=m, f=FINAL_FILTER)
            for r in runs for p in probands_for_run(r) for m in FINAL_METHODS]

out_coverages = [trio_mask_path(p, r).replace(".callable.bed.gz", ".callable.coverage")
                 for r in runs for p in probands_for_run(r)]

out_dnms   = _per_run(out_path + "/dnms/dnms_{proband}_{run}.{method}.{f}.vcf.gz")
out_phased = _per_run(out_path + "/dnms/phased_dnms_{proband}_{run}.{method}.{f}.tsv")
out_pooha  = _per_run(out_path + "/dnms/pooha_dnms_{proband}_{run}.{method}.{f}.tsv")
out_igv    = _per_run(out_path + "/dnms/igv/{proband}_{run}.{method}.{f}.igv.html")

out_fnr = ([f"{out_path}/dnms/fnr/{p}_{c}_{r}_expected_hets.tsv"
            for r in runs for p in probands_for_run(r) for c in autosomal_chroms]
           + [f"{out_path}/dnms/fnr/{r}_perproband_perchrom_fnr.tsv" for r in runs])

# Ultima depth: per-sample mean depths + the callability masks derived from them
ultima_trio_members = sorted({m for p in ultima_probands for m in trio_members(p)})
out_ultima_depth = ([f"{out_path}/mosdepth/ultima/all_summary_ultima.tsv"]
                    if ULTIMA_RUN in runs else [])

# Ultima-vs-Illumina coverage audit: only defined for trios both arms call.
out_ultima_audit = ([f"{out_path}/dnms/ultima_vs_illumina/{p}_{m}.coverage_audit.tsv"
                     for p in shared_probands() for m in FINAL_METHODS]
                    + ([f"{out_path}/dnms/ultima_vs_illumina/all_coverage_audit.tsv"]
                       if shared_probands() else []))

out_count = []

# Global wildcard constraints
wildcard_constraints:
    proband="MCC[0-9]+|SAMN[0-9]+",
    parent="MCC[0-9]+|SAMN[0-9]+",
    chrom="chr[0-9]+|chr[XY]",
    method="(?:dng|dnm2|naive|fdng)",
    filter="(?:[a-zA-Z-]+)",
    prob="(?:20|40|60|80|99)",
    run=f"{config['name']}|{ULTIMA_RUN}",

rule all:
    input:
        out_coverages, out_valid, out_dnms, out_igv, out_fnr, out_phased, out_pooha, out_ultima_depth, out_ultima_audit, #out_count

################################################################################
##### COHORT VARIANTS THAT DNM CANDIDATES ARE SUBTRACTED AGAINST
################################################################################

rule extract_high_mac_snps:
    input:
        vcf = config["vcf_path"],
        tbi = config["vcf_path"] + ".tbi"
    output:
        f"{out_path}/mergedpanel/high_mac_snps/{{chrom}}_{config['name']}.cohort-mac.bed.gz"
    params:
        min_mac = 4
    resources: runtime=12*60
    shell:
        # Note that I have a custom awk for computing the MAC bed because a bunch of calls in the raw VCF are multi-allelic SNPs and or indels.
        """
        bcftools query -r {wildcards.chrom} -f '%CHROM\t%POS0\t%REF\t%ALT\t%AN\t%AC\n' {input.vcf} | \
        awk -v min_mac={params.min_mac} 'BEGIN {{ OFS="\t" }} {{
            an = $5
            if (an == "." || an + 0 == 0) next
            split($4, alt, ",")
            n_ac = split($6, ac, ",")
            n_allele = 0; non_ref = 0
            for (i = 1; i <= n_ac; i++) {{
                if (ac[i] == ".") ac[i] = 0
                non_ref += ac[i] + 0
                if (alt[i] != "*") count[++n_allele] = ac[i] + 0
            }}
            count[++n_allele] = an - non_ref
            first = -1; second = -1
            for (i = 1; i <= n_allele; i++) {{
                if (count[i] > first) {{ second = first; first = count[i] }}
                else if (count[i] > second) second = count[i]
            }}
            if (second >= min_mac) print $1, $2, $2 + length($3)
            delete count
        }}' | \
        bgzip > {output}
        """

rule concat_sort_high_mac_snps:
    input:
        expand(f"{out_path}/mergedpanel/high_mac_snps/{{chrom}}_{config['name']}.cohort-mac.bed.gz", chrom=autosomal_chroms)
    output:
        f"{out_path}/mergedpanel/high_mac_snps/{config['name']}.cohort-mac.sorted.bed.gz"
    shell:
        """
        zcat {input} | \
        sort -k1,1 -k2,2n | \
        bedtools merge -i - | \
        bgzip > {output}
        """

################################################################################
##### GET CALLABILITY MASK FOR EACH TRIO
################################################################################


def get_trio_callability_beds(proband_id, run):
    """Per-sample callability masks for a trio.

    Both arms now derive these from mosdepth read depth, with the same bins and the
    same flags -- see the DEPTH + CALLABILITY section for why the Illumina arm no
    longer uses depth.snake's gVCF-derived masks. depth.snake still builds those for
    the population analyses; nothing here reads them any more.
    """
    sub = "mdepth-ultima" if run == ULTIMA_RUN else "mdepth-dnm"
    return [f"{out_path}/callable/{sub}/{mcc_id}_{depth_threshold}.callable.bed"
            for mcc_id in trio_members(proband_id)]

rule trio_callable:
    input: lambda wildcards: get_trio_callability_beds(wildcards.proband, config['name'])
    output: f"{out_path}/dnms/callable/{{proband}}_{depth_threshold}.callable.bed.gz"
    wildcard_constraints:
        proband="MCC[0-9]+|SAMN[0-9]+",
    params:
        num_cov_genomes=2 # need to cover all genomes (greater than 2; out of three beds)
    run:
        out_bed = f"{out_path}/dnms/callable/{wildcards.proband}_{depth_threshold}.callable.bed"
        in_files_str = " ".join(input)
        shell("bedtools multiinter -i {in_files_str} | awk 'BEGIN {{OFS=\"\\t\"}} $4 > {params.num_cov_genomes} {{print $1, $2, $3, $4}}' > {out_bed}")
        shell(f"gzip -f {out_bed}")

rule trio_callable_ultima:
    input: lambda wildcards: get_trio_callability_beds(wildcards.proband, ULTIMA_RUN)
    output: f"{out_path}/dnms/callable/{ULTIMA_RUN}/{{proband}}_{depth_threshold}.callable.bed.gz"
    wildcard_constraints:
        proband="MCC[0-9]+|SAMN[0-9]+",
    params:
        num_cov_genomes=2 # need to cover all genomes (greater than 2; out of three beds)
    run:
        out_bed = f"{out_path}/dnms/callable/{ULTIMA_RUN}/{wildcards.proband}_{depth_threshold}.callable.bed"
        os.makedirs(os.path.dirname(out_bed), exist_ok=True)
        in_files_str = " ".join(input)
        shell("bedtools multiinter -i {in_files_str} | awk 'BEGIN {{OFS=\"\\t\"}} $4 > {params.num_cov_genomes} {{print $1, $2, $3, $4}}' > {out_bed}")
        shell(f"gzip -f {out_bed}")

rule chroms_bed:
    input: "data/ref/calJac4.chrom.sizes"
    output: "data/ref/calJac4.chrom.sizes.bed"
    shell:
        "awk '{{print $1 \"\\t0\\t\" $2}}' {input} > {output}"

rule callable_coverage:
    input: "data/ref/calJac4.chrom.sizes.bed", f"{out_path}/dnms/callable/{{proband}}_{depth_threshold}.callable.bed.gz"
    output: f"{out_path}/dnms/callable/{{proband}}_{depth_threshold}.callable.coverage"
    wildcard_constraints: proband="MCC[0-9]+|SAMN[0-9]+"
    run:
        shell(f"bedtools coverage -a {input[0]} -b {input[1]} > {output[0]}")

rule callable_coverage_ultima:
    input: "data/ref/calJac4.chrom.sizes.bed", f"{out_path}/dnms/callable/{ULTIMA_RUN}/{{proband}}_{depth_threshold}.callable.bed.gz"
    output: f"{out_path}/dnms/callable/{ULTIMA_RUN}/{{proband}}_{depth_threshold}.callable.coverage"
    wildcard_constraints: proband="MCC[0-9]+|SAMN[0-9]+"
    run:
        shell(f"bedtools coverage -a {input[0]} -b {input[1]} > {output[0]}")

################################################################################
##### DEPTH + CALLABILITY (BOTH ARMS)
#####
##### Both arms use mosdepth quantized read depth at --mapq 20, keeping
##### the bins inside [depth_threshold, 3 x genome-wide mean].
################################################################################

def write_mosdepth_mask(quantized, summary, mcc_id, bound, out_bed):
    """Per-sample callability mask from mosdepth quantized depth.

    Keeps every quantize bin lying entirely within [bound, 3 x mean depth]. Because
    the bins are the same on both arms, an Illumina and an Ultima mask mean the same
    thing and the ultima_vs_illumina audit compares like with like.
    """
    dp_upper_bound_multiplier = 3
    mdepth = pl.read_csv(summary, has_header=False, separator="\t")
    mean_depth = mdepth.filter(
        (pl.col("column_1") == "total") & (pl.col("column_7") == mcc_id)
    )["column_4"][0]
    upper_bound = mean_depth * dp_upper_bound_multiplier
    edges = [int(e) for e in MOSDEPTH_BINS.rstrip(":").split(":")]
    keep = [f"{lo}:{hi}" for lo, hi in zip(edges, edges[1:])
            if lo >= int(bound) and hi <= upper_bound]
    assert keep, (f"{mcc_id}: no quantize bin within "
                  f"[{bound}, {upper_bound:.1f}] -- mean depth {mean_depth:.1f}")
    print(f"{mcc_id}: mean={mean_depth:.1f} upper={upper_bound:.1f} bins={keep}")
    pattern = "|".join(b + "$" for b in keep)
    with tempfile.TemporaryDirectory(dir="/mnt/scratch/rodrigmu/tmp") as tmpdir:
        tmp_bed = os.path.join(tmpdir, "callable.bed")
        shell(f"zgrep -E '{pattern}' {quantized} > {tmp_bed}")
        shell(f"bedtools merge -i {tmp_bed} > {out_bed}")


rule mosdepth_dnm:
    """
    Fine-binned Illumina depth for the DNM callability masks.
    """
    input:
        bcram = lambda wildcards: bcram_by_id[wildcards.mcc_id],
        index = lambda wildcards: re.sub(r"\.(b|cr)am$", r".\1am.\1ai",
                                         bcram_by_id[wildcards.mcc_id])
    output:
        summary = f"{out_path}/mosdepth/dnm/{{mcc_id}}.mosdepth.summary.txt",
        globaldist = f"{out_path}/mosdepth/dnm/{{mcc_id}}.mosdepth.global.dist.txt",
        quantized = f"{out_path}/mosdepth/dnm/{{mcc_id}}.quantized.bed.gz"
    wildcard_constraints: mcc_id="(?:MCC|SAMN)[0-9]+"
    resources: cpus_per_task=4, mem_mb=16000, runtime=8*60
    run:
        fasta = f"--fasta {path_to_ref} " if "cram" in input.bcram else ""
        shell("mosdepth --no-per-base --mapq 20 --quantize {MOSDEPTH_BINS} "
              f"{fasta}-t 4 -x "
              "{out_path}/mosdepth/dnm/{wildcards.mcc_id} {input.bcram}")

rule callable_from_mosdepth_dnm:
    """Per-sample Illumina callability mask from read depth."""
    input:
        quantized = f"{out_path}/mosdepth/dnm/{{mcc_id}}.quantized.bed.gz",
        summary = mean_depth_table(config["name"])
    output:
        f"{out_path}/callable/mdepth-dnm/{{mcc_id}}_{{bound}}.callable.bed"
    wildcard_constraints: mcc_id="(?:MCC|SAMN)[0-9]+", bound="5|10|15|20"
    run:
        write_mosdepth_mask(input.quantized, input.summary,
                            wildcards.mcc_id, wildcards.bound, output[0])

rule mosdepth_ultima:
    input:
        cram = lambda wildcards: ultima_cram(wildcards.mcc_id),
        crai = lambda wildcards: ultima_cram(wildcards.mcc_id) + ".crai"
    output:
        summary = f"{out_path}/mosdepth/ultima/{{mcc_id}}.mosdepth.summary.txt",
        globaldist = f"{out_path}/mosdepth/ultima/{{mcc_id}}.mosdepth.global.dist.txt",
        quantized = f"{out_path}/mosdepth/ultima/{{mcc_id}}.quantized.bed.gz"
    wildcard_constraints: mcc_id="(?:MCC|SAMN)[0-9]+"
    resources: cpus_per_task=4, mem_mb=16000, runtime=8*60
    run:
        shell("mosdepth --no-per-base --mapq 20 --quantize {MOSDEPTH_BINS} "
              "--fasta {path_to_ref} -t 4 -x "
              "{out_path}/mosdepth/ultima/{wildcards.mcc_id} {input.cram}")

rule ultima_mean_depths:
    """Per-sample overall mean depth for the 24 Ultima trio members."""
    input:
        [f"{out_path}/mosdepth/ultima/{mcc_id}.mosdepth.summary.txt" for mcc_id in ultima_trio_members]
    output:
        f"{out_path}/mosdepth/ultima/all_summary_ultima.tsv"
    run:
        shell(f"rm -f {output[0]}")
        for mcc_id in ultima_trio_members:
            shell(f"tail -n +2 {out_path}/mosdepth/ultima/{mcc_id}.mosdepth.summary.txt "
                  f"| sed 's/$/\t{mcc_id}/' >> {output[0]}")

rule callable_from_mosdepth_ultima:
    """
    Per-sample callability mask from Ultima read depth.
    """
    input:
        quantized = f"{out_path}/mosdepth/ultima/{{mcc_id}}.quantized.bed.gz",
        summary = f"{out_path}/mosdepth/ultima/all_summary_ultima.tsv"
    output:
        f"{out_path}/callable/mdepth-ultima/{{mcc_id}}_{{bound}}.callable.bed"
    wildcard_constraints: mcc_id="(?:MCC|SAMN)[0-9]+", bound="5|10|15|20"
    run:
        write_mosdepth_mask(input.quantized, input.summary,
                            wildcards.mcc_id, wildcards.bound, output[0])


################################################################################
##### CALLING DNMS
################################################################################

def get_trio_bams(proband_id, run):
    """Proband, sire, dam alignments -- Illumina b/crams or Ultima crams."""
    members = trio_members(proband_id)
    if run == ULTIMA_RUN:
        return [ultima_cram(mcc_id) for mcc_id in members]
    return [bcram_by_id[mcc_id] for mcc_id in members]

def call_trio(wildcards, input, output, pileup_opts):
    """mpileup|call one trio for one chromosome, then reconcile sample names.

    Shared by bcf_call and bcf_call_ultima; the two differ only in pileup_opts.
    """
    tmp_vcf_samples = f"{out_path}/dnms/{wildcards.proband}_{wildcards.chrom}_{wildcards.run}_vcf.samples"
    tmp_samples = f"{out_path}/dnms/{wildcards.proband}_{wildcards.chrom}_{wildcards.run}.samples"
    tmp_bcf = f"{out_path}/dnms/{wildcards.proband}_{wildcards.chrom}_{wildcards.run}.tmp.reheaded.bcf"
    samples_with_discordant_names = f"{out_path}/dnms/{wildcards.run}.samples_with_discordant_names"
    trio = trios.filter(pl.col("mcc_id") == wildcards.proband)[["mcc_id", "sire", "dam"]].to_dicts()[0]
    # mpileup is piped directly into call: the uncompressed pileup is many GB per trio/chrom and is never needed on disk
    shell(f"set -o pipefail; bcftools mpileup {pileup_opts} -r {wildcards.chrom} -a AD,QS,SP -f {path_to_ref} -Ou {input[0]} {input[1]} {input[2]} | bcftools call -V indels -mv -Ob -o {output[0]}") # I want to err on the side of calling more indels to make sure SNP DNMs are real downstream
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


rule bcf_call:
    input: lambda wildcards: get_trio_bams(wildcards.proband, wildcards.run)
    output: temp(f"{out_path}/dnms/{{proband}}_{{chrom}}_{{run}}.raw.bcf")
    wildcard_constraints:
        chrom="chr[0-9]+|chr[XY]",
        proband="MCC[0-9]+|SAMN[0-9]+",
        run=config['name']
    run:
        call_trio(wildcards, input, output, "")


rule bcf_call_ultima:
    """
    Trio calling on the Ultima CRAMs.
    """
    input: lambda wildcards: get_trio_bams(wildcards.proband, wildcards.run)
    output: temp(f"{out_path}/dnms/{{proband}}_{{chrom}}_{{run}}.raw.bcf")
    wildcard_constraints:
        chrom="chr[0-9]+|chr[XY]",
        proband="MCC[0-9]+|SAMN[0-9]+",
        run=ULTIMA_RUN
    resources:
        runtime=24*60, mem_mb=16000
    run:
        call_trio(wildcards, input, output, "-X ultima")


rule bcf_filter:
    # Callability mask applied downstream; listing it here would re-trigger mpileup|call on threshold changes.
    input: f"{out_path}/dnms/{{proband}}_{{chrom}}_{{run}}.raw.bcf"
    output:
        f"{out_path}/dnms/callset_{{proband}}_{{chrom}}_{{run}}.filtered.vcf.gz",
        f"{out_path}/dnms/filter_counts/{{proband}}_{{chrom}}_{{run}}.filter_counts.tsv"
    wildcard_constraints:
        proband="MCC[0-9]+|SAMN[0-9]+",
        chrom="chr[0-9]+|chr[XY]"
    run:
        tmp_filtered1 = f"{out_path}/dnms/{wildcards.proband}_{wildcards.chrom}_{wildcards.run}.tmp.filtered1.bcf"
        tmp_filtered2 = f"{out_path}/dnms/{wildcards.proband}_{wildcards.chrom}_{wildcards.run}.tmp.filtered2.vcf.gz"
        os.makedirs(f"{out_path}/dnms/filter_counts", exist_ok=True)
        n_raw = shell(f"bcftools view -H {input[0]} | wc -l", read=True).strip()
        shell(f"bcftools filter -e \"MQ < 30 || MQBZ < -3 || RPBZ < -3 || RPBZ > 3 || FORMAT/SP > 32 || SCBZ > 3\" -Ou -o {tmp_filtered1} {input[0]}")# default from https://www.htslib.org/workflow/filter.html, minus QUAL/DP, because QD should be low for DNMs
        shell(f"bcftools view -m2 -M2 {tmp_filtered1} -Ou -o {tmp_filtered2}")
        shell(f"bcftools +fill-tags {tmp_filtered2} -Oz -o {output[0]} -- -t FORMAT/VAF")
        n_filtered = shell(f"bcftools view -H {output[0]} | wc -l", read=True).strip()
        with open(output[1], "w") as fh:
            print(f"{wildcards.proband}\t{wildcards.chrom}\t{wildcards.run}\t{n_raw}\t{n_filtered}", file=fh)
        shell(f"rm -f {tmp_filtered1} {tmp_filtered2}")

rule expected_hets_in_proband:
    input: f"{out_path}/dnms/callset_{{proband}}_{{chrom}}_{{run}}.filtered.vcf.gz", lambda wildcards: trio_mask_path(wildcards.proband, wildcards.run)
    output: f"{out_path}/dnms/fnr/{{proband}}_{{chrom}}_{{run}}_expected_hets.tsv"
    wildcard_constraints:
        method = "(?:dng|dnm2|naive|fdng)",
        chrom="chr[0-9]+|chr[XY]",
        proband="MCC[0-9]+|SAMN[0-9]+"
    run:
        with tempfile.TemporaryDirectory(dir="/mnt/scratch/rodrigmu/tmp") as tmpdir:
            tmp_file = os.path.join(tmpdir, 'tmp.vcf')
            tmp2_file = os.path.join(tmpdir, 'tmp2.vcf')
            shell(f"bedtools intersect -a {input[0]} -b {input[1]} -header -wa -u > {tmp_file}")
            # Informative = RR x AA; measures PARENT_MAX_VAF false-negative rate (cost is q**2).
            INF = 'GT[0]="het" && ((GT[1]="RR" && GT[2]="AA") || (GT[1]="AA" && GT[2]="RR"))'
            SIRE_RR = 'GT[0]="het" && GT[1]="RR" && GT[2]="AA"'
            DAM_RR = 'GT[0]="het" && GT[1]="AA" && GT[2]="RR"'
            PARENT_MAX_VAF = 0.05
            SIRE_FAIL = f"FMT/AD[1:1]/(FMT/AD[1:0]+FMT/AD[1:1]) > {PARENT_MAX_VAF}"
            DAM_FAIL = f"FMT/AD[2:1]/(FMT/AD[2:0]+FMT/AD[2:1]) > {PARENT_MAX_VAF}"

            def n_records(vcf, include, exclude=None):
                cmd = (f"bcftools view -i '{include}' -Ou {vcf} | bcftools view -H -e '{exclude}'"
                       if exclude else f"bcftools view -H -i '{include}' {vcf}")
                return int(shell(f"{cmd} | wc -l", read=True).strip())

            num_informative_snps = n_records(tmp_file, INF)
            vaf_lower_thresh = 0.3
            vaf_upper_thresh = 0.7
            shell(f"bcftools view -e \"FORMAT/VAF[0:0]<{vaf_lower_thresh} || FORMAT/VAF[0:0]>{vaf_upper_thresh}\" -Ov -o {tmp2_file} {tmp_file}")
            num_informative_snps_after_vaf = n_records(tmp2_file, INF)
            num_parent_testable = n_records(tmp2_file, SIRE_RR) + n_records(tmp2_file, DAM_RR)
            num_parent_pass = (n_records(tmp2_file, SIRE_RR, SIRE_FAIL)
                               + n_records(tmp2_file, DAM_RR, DAM_FAIL))
            tpr_vaf = (num_informative_snps_after_vaf / num_informative_snps
                       if num_informative_snps else 0.0)
            q = num_parent_pass / num_parent_testable if num_parent_testable else 0.0
            tpr = tpr_vaf * q * q
            with open(output[0], "w") as fh:
                print(f"{wildcards.proband}\t{wildcards.chrom}\t{num_informative_snps}"
                      f"\t{num_informative_snps_after_vaf}\t{tpr_vaf}"
                      f"\t{num_parent_testable}\t{num_parent_pass}\t{q}\t{tpr}", file=fh)

rule aggregate_fnr:
    input:
        lambda wildcards: [f"{out_path}/dnms/fnr/{proband}_{chrom}_{wildcards.run}_expected_hets.tsv"
                           for proband in probands_for_run(wildcards.run)
                           for chrom in autosomal_chroms]
    output:
        f"{out_path}/dnms/fnr/{{run}}_perproband_perchrom_fnr.tsv"
    run:
        shell(f"cat {input} > {output[0]}")


rule bcf_dnm:
    input: f"{out_path}/dnms/callset_{{proband}}_{{chrom}}_{{run}}.filtered.vcf.gz", lambda wildcards: trio_mask_path(wildcards.proband, wildcards.run), "data/ref/calJac4.mappable.bed", f"{out_path}/mergedpanel/high_mac_snps/{config['name']}.cohort-mac.sorted.bed.gz"
    output: f"{out_path}/dnms/dnms_{{proband}}_{{chrom}}_{{run}}.{{method}}.all.vcf.gz", temp(f"{out_path}/dnms/dnms_{{proband}}_{{chrom}}_{{run}}.{{method}}.cluster.vcf.gz"), temp(f"{out_path}/dnms/dnms_{{proband}}_{{chrom}}_{{run}}.{{method}}.cluster-callable.vcf.gz"), temp(f"{out_path}/dnms/dnms_{{proband}}_{{chrom}}_{{run}}.{{method}}.cluster-callable-mappable.vcf.gz"), temp(f"{out_path}/dnms/dnms_{{proband}}_{{chrom}}_{{run}}.{{method}}.cluster-callable-mappable-het.vcf.gz"), temp(f"{out_path}/dnms/dnms_{{proband}}_{{chrom}}_{{run}}.{{method}}.cluster-callable-mappable-het-vaf.vcf.gz"), temp(f"{out_path}/dnms/dnms_{{proband}}_{{chrom}}_{{run}}.{{method}}.cluster-callable-mappable-het-vaf-ad.vcf.gz"), temp(f"{out_path}/dnms/dnms_{{proband}}_{{chrom}}_{{run}}.{{method}}.cluster-callable-mappable-het-vaf-ad-mac.vcf.gz")
    params: distance=20
    wildcard_constraints:
        method = "(?:dng|dnm2|naive|fdng)",
        chrom="chr[0-9]+|chr[XY]",
        proband="MCC[0-9]+|SAMN[0-9]+"
    run:
        trio = trios.filter(pl.col("mcc_id") == wildcards.proband)[["mcc_id", "sire", "dam"]].to_dicts()[0]
        proband_file = f"{out_path}/dnms/{wildcards.proband}_{wildcards.chrom}_proband_{wildcards.run}.smp" # bcftools filter need a file with sample names (or by index, but vcfs are not ordered grr)
        shell(f"echo '{trio['mcc_id']}' > {proband_file}")
        if wildcards.method == "fdng":
            method_str = "--with-pPL --dnm-tag DNM:prob"
        elif wildcards.method == "dng":
            method_str = "--use-DNG --dnm-tag DNM:prob"
        elif wildcards.method == "naive":
            method_str = "--use-NAIVE --dnm-tag DNM:flag"
        else:
            method_str = "--dnm-tag DNM:prob"
        tmp_dnm = f"{out_path}/dnms/dnms_{wildcards.proband}_{wildcards.chrom}_{wildcards.run}.{wildcards.method}.tmp.bcf"
        tmp2_dnm = f"{out_path}/dnms/dnms_{wildcards.proband}_{wildcards.chrom}_{wildcards.run}.{wildcards.method}.tmp2.bcf"
        tmp21_dnm = f"{out_path}/dnms/dnms_{wildcards.proband}_{wildcards.chrom}_{wildcards.run}.{wildcards.method}.tmp21.bcf"
        # 0. call DNMs; remove SNPs with no DNMs, super low DNM probability, or DP below the threshold
        shell(f"bcftools +trio-dnm2 -p {trio['mcc_id']},{trio['sire']},{trio['dam']} {method_str} -Ou -o {tmp_dnm} {input[0]}")
        shell(f"bcftools view -e 'FORMAT/DNM[0]=\".\"' -Ou -o {tmp2_dnm} {tmp_dnm}")
        shell(f"bcftools view -e \"FORMAT/DNM[@{proband_file}] < 0.05\" -Ou -o {tmp21_dnm} {tmp2_dnm}")
        shell(f"bcftools view -i 'SUM(FMT/AD[0:])>={depth_threshold} & SUM(FMT/AD[1:])>={depth_threshold} & SUM(FMT/AD[2:])>={depth_threshold}' -Oz -o {output[0]} {tmp21_dnm}")
        # 1. remove clusters
        shell(f"python scripts/discard_snp_clusters.py {output[0]} {output[1]} --distance {params.distance}")
        # 2. remove SNPs within low callability regions
        tmp3_dnm = f"{out_path}/dnms/dnms_{wildcards.proband}_{wildcards.chrom}_{wildcards.run}.{wildcards.method}.tmp3.vcf"
        shell(f"bedtools intersect -a {output[1]} -b {input[1]} -header -wa -u > {tmp3_dnm}")
        shell(f"gzip -c {tmp3_dnm} > {output[2]}")
        # 3. remove SNPs within low mappability regions
        tmp4_dnm = f"{out_path}/dnms/dnms_{wildcards.proband}_{wildcards.chrom}_{wildcards.run}.{wildcards.method}.tmp4.vcf"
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
        # 6. remove SNPs where either parent supports the alt allele above PARENT_MAX_VAF.
        PARENT_MAX_VAF = 0.05
        shell(f"bcftools view -e \"FMT/AD[1:1]/(FMT/AD[1:0]+FMT/AD[1:1]) > {PARENT_MAX_VAF} || FMT/AD[2:1]/(FMT/AD[2:0]+FMT/AD[2:1]) > {PARENT_MAX_VAF}\" -Oz -o {output[6]} {output[5]}")
        # 7. remove SNPs with high MAC
        tmp6_dnm = f"{out_path}/dnms/dnms_{wildcards.proband}_{wildcards.chrom}_{wildcards.run}.{wildcards.method}.tmp6.vcf"
        shell(f"bedtools subtract -a {output[6]} -b {input[3]} -header -wa -u > {tmp6_dnm}")
        shell(f"gzip -c {tmp6_dnm} > {output[7]}")
        # Remove all tmp files
        shell(f"rm -f {tmp_dnm} {tmp2_dnm} {tmp3_dnm} {tmp4_dnm} {tmp6_dnm} {tmp21_dnm} {proband_file}")

rule aggregate_bcf_dnms:
    input:
        [f"{out_path}/dnms/dnms_{{proband}}_{chrom}_{{run}}.{{method}}.{{filter}}.vcf.gz" for chrom in autosomal_chroms]
    output:
        f"{out_path}/dnms/dnms_{{proband}}_{{run}}.{{method}}.{{filter}}.vcf.gz"
    wildcard_constraints:
        method = "(?:dng|dnm2|naive|fdng)",
        filter= "(?:[a-zA-Z-]+)"
    run:
        input_str = " ".join(input)
        shell(f"bcftools concat -Ov -o {output[0]} {input_str}")
        shell(f"bcftools index -f {output[0]}")

rule get_igv_plot:
    input: f"{out_path}/dnms/dnms_{{proband}}_{{run}}.{{method}}.{{filter}}.vcf.gz"
    output: f"{out_path}/dnms/igv/{{proband}}_{{run}}.{{method}}.{{filter}}.igv.html"
    run:
        bams = get_trio_bams(wildcards.proband, wildcards.run)
        shell(f"create_report {input[0]} --tracks {input[0]} {bams[0]} {bams[1]} {bams[2]} --fasta data/ref/calJac4.fa --flanking 50 --sort STRAND --output {output[0]}")

################################################################################
##### PHASING DNMS
################################################################################

rule index_trio_vcf:
    input: f"output/dnms/callset_{{proband}}_{{chrom}}_{{run}}.filtered.vcf.gz"
    output: temp(f"output/dnms/callset_{{proband}}_{{chrom}}_{{run}}.filtered.vcf.gz.tbi")
    wildcard_constraints:
        chrom="chr[0-9]+|chr[XY]",
        proband="MCC[0-9]+|SAMN[0-9]+",
        method = "(?:dng|dnm2|naive|fdng)",
        filter= "(?:[a-zA-Z-]+)"
    run:
        shell(f"tabix -p vcf {input[0]}")

rule phase_dnms:
    input: dnms = f"{out_path}/dnms/dnms_{{proband}}_{{chrom}}_{{run}}.{{method}}.{{filter}}.vcf.gz", trio_vcf = f"output/dnms/callset_{{proband}}_{{chrom}}_{{run}}.filtered.vcf.gz", index_trio_vcf=f"output/dnms/callset_{{proband}}_{{chrom}}_{{run}}.filtered.vcf.gz.tbi"
    output: temp(f"{out_path}/dnms/phased_dnms_{{proband}}_{{chrom}}_{{run}}.{{method}}.{{filter}}.tsv")
    wildcard_constraints:
        method = "(?:dng|dnm2|naive|fdng)",
        filter= "(?:[a-zA-Z-]+)"
    run:
        trio = trios.filter(pl.col("mcc_id") == wildcards.proband)[["mcc_id", "sire", "dam"]].to_dicts()[0]
        trio_str = f"{trio['mcc_id']}|{trio['sire']}|{trio['dam']}"
        trio_bams = get_trio_bams(wildcards.proband, wildcards.run)
        with tempfile.TemporaryDirectory(dir="/mnt/scratch/rodrigmu/tmp") as tmpdir:
            tmp_query = os.path.join(tmpdir, 'tmp_query.tsv')
            shell(f"bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' {input.dnms} > {tmp_query}")
            if os.stat(tmp_query).st_size == 0:
                # If the file is empty, create an empty output file
                shell(f"touch {output[0]}")
            else:
                df = pl.read_csv(tmp_query, separator="\t", has_header=False, new_columns=["chrom","pos","ref","alt"])
                gq_dp_filter = (
                    'N_PASS( SUM(FMT/AD)>5 & ('
                    ' (GT="RR" & FMT/PL[:1]>20 & FMT/PL[:2]>20)'
                    ' | (GT="RA" & FMT/PL[:0]>20 & FMT/PL[:2]>20)'
                    ' | (GT="AA" & FMT/PL[:0]>20 & FMT/PL[:1]>20) ) )=3'
                )
                vcf_path = os.path.join(tmpdir, 'phase_vars.vcf.gz')
                shell(f"bcftools view -i '{gq_dp_filter}' {input.trio_vcf} -Oz -o {vcf_path}")
                shell(f"tabix -p vcf {vcf_path}")
                df = df.with_columns(
                    id=pl.lit(wildcards.proband),
                    vcfs=pl.lit(f"{vcf_path}|{vcf_path}|{vcf_path}"),
                    vcf_ids=pl.lit(f"{trio_str}"),
                    cram=pl.lit(f"{trio_bams[0]}")
                )
                tmp_pmd_file = os.path.join(tmpdir, f'tmp_pmd_file.tsv')
                df.write_csv(tmp_pmd_file, separator="\t")
                print(vcf_path, trio_str, trio_bams)
                shell(f"python scripts/phase_my_denovos.py -dnmfile {tmp_pmd_file} -outfile {output[0]} > /dev/null")

rule aggregate_phased_dnms:
    input:
        [f"{out_path}/dnms/phased_dnms_{{proband}}_{chrom}_{{run}}.{{method}}.{{filter}}.tsv" for chrom in autosomal_chroms]
    output:
        f"{out_path}/dnms/phased_dnms_{{proband}}_{{run}}.{{method}}.{{filter}}.tsv"
    run:
        input_str = " ".join(input)
        shell("awk 'FNR==1 {{ if (seen) next; seen=1 }} {{ print }}' {input_str} > {output[0]}")

rule pooha_phase_dnms:
    input:
        dnms = f"{out_path}/dnms/dnms_{{proband}}_{{chrom}}_{{run}}.{{method}}.{{filter}}.vcf.gz",
        trio_vcf = f"output/dnms/callset_{{proband}}_{{chrom}}_{{run}}.filtered.vcf.gz",
        trio_vcf_index = f"output/dnms/callset_{{proband}}_{{chrom}}_{{run}}.filtered.vcf.gz.tbi"
    output:
        temp(f"{out_path}/dnms/pooha_dnms_{{proband}}_{{chrom}}_{{run}}.{{method}}.{{filter}}.tsv")
    params:
        window = 5000
    run:
        trio = trios.filter(pl.col("mcc_id") == wildcards.proband)[["mcc_id", "sire", "dam"]].to_dicts()[0]
        proband_cram = get_trio_bams(wildcards.proband, wildcards.run)[0]
        with tempfile.TemporaryDirectory(dir="/mnt/scratch/rodrigmu/tmp") as tmp_dir:
            dnm_pos = os.path.join(tmp_dir, "dnm_pos.tsv")
            shell(f"bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' {input.dnms} > {dnm_pos}")
            if os.stat(dnm_pos).st_size == 0:
                # no DNMs on this chrom; aggregate_pooha_dnms' awk skips empty files
                shell(f"touch {output[0]}")
            else:
                windows_bed = os.path.join(tmp_dir, "windows.bed")
                shell(f"awk 'BEGIN{{{{OFS=\"\\t\"}}}}{{{{s=$2-{params.window}; if(s<0) s=0; print $1, s, $2+{params.window}}}}}' {dnm_pos} | sort -k1,1 -k2,2n | bedtools merge -i - > {windows_bed}")
                pooha_in = os.path.join(tmp_dir, "pooha_in.vcf.gz")
                shell(f"bcftools view -R {windows_bed} {input.trio_vcf} -Oz -o {pooha_in}")
                shell(f"tabix -p vcf {pooha_in}")
                pooha_raw = os.path.join(tmp_dir, "pooha_raw.tsv")
                shell(f"python scripts/pooha.py {pooha_in} {trio['sire']} {trio['dam']} {trio['mcc_id']} {proband_cram} --reference {path_to_ref} --output_variants all_het > {pooha_raw}")
                # POOHA prints space-separated, and its "ref"/"alt" columns are really the child's
                poo = pl.read_csv(pooha_raw, separator=" ")
                poo = poo.rename({"ref": "child_a1", "alt": "child_a2"}).drop("child")
                poo = poo.with_columns(pl.col("pos").cast(pl.Int64))
                dnm_df = pl.read_csv(dnm_pos, separator="\t", has_header=False, new_columns=["chrom", "pos", "ref", "alt"])
                joined = dnm_df.join(poo, on=["chrom", "pos"], how="left")
                joined = joined.with_columns(id=pl.lit(wildcards.proband))
                joined = joined.select(["chrom", "pos", "ref", "alt", "id", "child_a1", "child_a2",
                                        "ParentOfOrigin", "method", "PoO_qual", "variant_type",
                                        "n_informative_reads", "n_informative_vars",
                                        "n_likely_somatic_reads", "n_conflicting_reads"])
                joined.write_csv(output[0], separator="\t")

rule aggregate_pooha_dnms:
    input:
        [f"{out_path}/dnms/pooha_dnms_{{proband}}_{chrom}_{{run}}.{{method}}.{{filter}}.tsv" for chrom in autosomal_chroms]
    output:
        f"{out_path}/dnms/pooha_dnms_{{proband}}_{{run}}.{{method}}.{{filter}}.tsv"
    run:
        input_str = " ".join(input)
        shell("awk 'FNR==1 {{ if (seen) next; seen=1 }} {{ print }}' {input_str} > {output[0]}")


################################################################################
##### ULTIMA vs ILLUMINA: IS THE ULTIMA DNM EXCESS A COVERAGE EFFECT?
################################################################################

rule ultima_illumina_coverage_audit:
    """Do the Ultima-only DNMs sit in territory that only Ultima covers well?

    Both callsets are already confined to their own run's trio callability mask (step 2 of
    bcf_dnm), so an Ultima-only call is inside the Ultima mask by construction. The real
    question is whether it lands in the slice of that mask Illumina cannot reach more often
    than the mask's own base-pair split predicts. That is what `enrichment` reports: the
    share of calls in a region divided by the share of callable bp in it, so >1 means the
    calls concentrate there. Each call set is normalised against the mask of the run that
    produced it, which is why `ultima_only` and `shared` are scored over the Ultima mask
    and `illumina_only` over the Illumina one.

    The row to read first is (dnm_set=ultima_only, region=ultima_only_bp): a high enrichment
    there is the coverage explanation. The complementary row (dnm_set=ultima_only,
    region=shared_bp) counts calls both platforms were equally able to see, where coverage
    cannot be the explanation.

    Both masks are now built the same way -- mosdepth quantized bins at --mapq 20, same
    edges, same 3x upper bound -- so ultima_only_bp is a depth difference and not a
    definitional one. That was not true while the Illumina arm used gVCF DP, and the
    difference ran the opposite way to what one might assume: the gVCF mask was the
    inflated one, so it understated the Ultima advantage rather than inventing it. On
    chr20 for the three trios tested, method-matching grew ultima_only from 15.0 to
    20.6 Mb. The remaining gap is real: these Ultima crams average ~30x against ~17-19x
    for the same animals on Illumina.
    """
    input:
        ult_vcf = f"{out_path}/dnms/dnms_{{proband}}_{ULTIMA_RUN}.{{method}}.{FINAL_FILTER}.vcf.gz",
        ill_vcf = f"{out_path}/dnms/dnms_{{proband}}_{config['name']}.{{method}}.{FINAL_FILTER}.vcf.gz",
        ult_mask = f"{out_path}/dnms/callable/{ULTIMA_RUN}/{{proband}}_{depth_threshold}.callable.bed.gz",
        ill_mask = f"{out_path}/dnms/callable/{{proband}}_{depth_threshold}.callable.bed.gz",
    output:
        f"{out_path}/dnms/ultima_vs_illumina/{{proband}}_{{method}}.coverage_audit.tsv"
    wildcard_constraints:
        proband="MCC[0-9]+|SAMN[0-9]+",
        method="(?:dng|dnm2|naive|fdng)"
    run:
        os.makedirs(os.path.dirname(output[0]), exist_ok=True)
        with tempfile.TemporaryDirectory(dir="/mnt/scratch/rodrigmu/tmp") as tmpdir:
            def j(name):
                return os.path.join(tmpdir, name)

            # NB: shell() runs .format() on whatever it is handed, so an f-string must not
            # leave any braces behind -- hence awk without an action block here, and the
            # arithmetic done in Python below rather than in awk.
            # Autosomes only, merged: bedtools multiinter emits adjacent fine-grained
            # intervals that subtract handles much faster once collapsed.
            for tag, src_bed in (("ult", input.ult_mask), ("ill", input.ill_mask)):
                shell(f"zcat {src_bed} | awk '$1 ~ /^chr[0-9]+$/' | cut -f1-3 "
                      f"| sort -k1,1 -k2,2n | bedtools merge -i - > {j(tag + '.bed')}")
            shell(f"bedtools intersect -a {j('ult.bed')} -b {j('ill.bed')} > {j('shared_bp.bed')}")
            shell(f"bedtools subtract -a {j('ult.bed')} -b {j('ill.bed')} > {j('ultima_only_bp.bed')}")
            shell(f"bedtools subtract -a {j('ill.bed')} -b {j('ult.bed')} > {j('illumina_only_bp.bed')}")

            for tag, src_vcf in (("ult", input.ult_vcf), ("ill", input.ill_vcf)):
                shell(f"bcftools query -f '%CHROM\t%POS0\t%POS\n' {src_vcf} "
                      f"| awk '$1 ~ /^chr[0-9]+$/' | sort -k1,1 -k2,2n > {j(tag + '_dnm.bed')}")
            shell(f"bedtools intersect -a {j('ult_dnm.bed')} -b {j('ill_dnm.bed')} -u "
                  f"> {j('shared_dnm.bed')}")
            shell(f"bedtools subtract -a {j('ult_dnm.bed')} -b {j('ill_dnm.bed')} -A "
                  f"> {j('ultima_only_dnm.bed')}")
            shell(f"bedtools subtract -a {j('ill_dnm.bed')} -b {j('ult_dnm.bed')} -A "
                  f"> {j('illumina_only_dnm.bed')}")

            def bp(bed):
                with open(bed) as fh:
                    return sum(int(f[2]) - int(f[1])
                               for f in (l.split("\t") for l in fh if l.strip()))

            def n_lines(bed):
                with open(bed) as fh:
                    return sum(1 for l in fh if l.strip())

            def n_in(dnm_bed, region_bed):
                hits = j("hits.bed")
                shell(f"bedtools intersect -a {dnm_bed} -b {region_bed} -u > {hits}")
                return n_lines(hits)

            region_bp = {r: bp(j(f"{r}.bed"))
                         for r in ("shared_bp", "ultima_only_bp", "illumina_only_bp")}
            # A call set is scored against the mask of the run that produced it.
            scored_over = {"ultima_only": ("shared_bp", "ultima_only_bp"),
                           "shared": ("shared_bp", "ultima_only_bp"),
                           "illumina_only": ("shared_bp", "illumina_only_bp")}

            with open(output[0], "w") as fh:
                print("proband\tmethod\tdnm_set\tn_dnms_total\tregion\tn_in_region"
                      "\tfrac_dnms\tregion_bp\tfrac_bp\tenrichment", file=fh)
                for dnm_set, regions in scored_over.items():
                    total = n_lines(j(f"{dnm_set}_dnm.bed"))
                    denom_bp = sum(region_bp[r] for r in regions)
                    for region in regions:
                        n = n_in(j(f"{dnm_set}_dnm.bed"), j(f"{region}.bed"))
                        frac_dnms = (n / total) if total else float("nan")
                        frac_bp = (region_bp[region] / denom_bp) if denom_bp else float("nan")
                        enrichment = (frac_dnms / frac_bp) if (total and frac_bp) else float("nan")
                        print(f"{wildcards.proband}\t{wildcards.method}\t{dnm_set}\t{total}"
                              f"\t{region}\t{n}\t{frac_dnms:.6f}\t{region_bp[region]}"
                              f"\t{frac_bp:.6f}\t{enrichment:.4f}", file=fh)


rule aggregate_ultima_illumina_audit:
    input:
        [f"{out_path}/dnms/ultima_vs_illumina/{p}_{m}.coverage_audit.tsv"
         for p in shared_probands() for m in FINAL_METHODS]
    output:
        f"{out_path}/dnms/ultima_vs_illumina/all_coverage_audit.tsv"
    run:
        shell(f"head -1 {input[0]} > {output[0]}")
        for f in input:
            shell(f"tail -n +2 {f} >> {output[0]}")


################################################################################
##### VALIDATING DNMs with 3rd generation offspring
################################################################################
"""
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


rule get_2nd_gen_dnms:
    input: f"{out_path}/dnms/dnms_{{parent}}_{config['name']}.{{method}}.{{filter}}.vcf.gz"
    output: f"{out_path}/dnms/{{parent}}_{config['name']}.{{method}}.{{filter}}_dnms.txt"
    run:
        shell(f"bcftools query -f '%CHROM\t%POS\n' {input[0]} > {output[0]}")

rule concat_3rd_gen_callsets:
    input: [f"{out_path}/dnms/callset_{{proband}}_{chrom}_{config['name']}.filtered.vcf.gz" for chrom in autosomal_chroms]
    output: f"{out_path}/dnms/callset_{{proband}}_{config['name']}.filtered.vcf.gz"
    run:
        input_str = " ".join(input)
        shell(f"bcftools concat -Ov -o {output[0]} {input_str}")
        shell(f"bcftools index -f {output[0]}")

rule get_het_dnms_in_3rd_gen:
    input: gen3_callset = f"{out_path}/dnms/callset_{{proband}}_{config['name']}.filtered.vcf.gz", gen2_dnms = f"{out_path}/dnms/{{parent}}_{config['name']}.{{method}}.{{filter}}_dnms.txt"
    output: inherited_dnms = f"{out_path}/dnms/{{proband}}-{{parent}}_{config['name']}.{{method}}.{{filter}}_het-sites.vcf.gz", counts=f"{out_path}/dnms/{{proband}}-{{parent}}_{config['name']}.{{method}}.{{filter}}_counts.tsv"
    shell:
        bcftools view -R {input.gen2_dnms} -i 'GT[0]="het"' {input.gen3_callset} -Oz -o {output.inherited_dnms}
        count1=$(zgrep -v '^#' {input.gen2_callset} | wc -l)
        count2=$(zgrep -v '^#' {output.inherited_dnms} | wc -l)
        echo -e "${{count1}}\t${{count2}}" >> {output.counts}

## Validate DNMs by counting the number of identified DNMs in MCC05653 appear in at least one of their children (they have 7!)
## Also count how many of 11519's DNMs appear in their children (1)
## 11563 1 child
## 11564 1 child
## 11557 1 child

# what proportion of the DNMs are being transmitted?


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