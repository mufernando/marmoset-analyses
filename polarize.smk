import polars as pl
import sys
import subprocess
import tempfile


# caution: path[0] is reserved for script path (or '' in REPL)
sys.path.insert(1, './scripts')
from workflow_support import *



path_to_fasta = "data/ref/calJac4.fa"
samples_path = "data/meta/samples_bcram_gvcf.tsv"
other_spp_path = "data/meta/other_spp_gvcfs.tsv"
ref_fasta = "data/ref/calJac4.fa.masked"
path_full_vcf = config["outgroup_vcf_path"]

path_to_chrom_sizes = "data/ref/calJac4.chrom.sizes"


# Read chrom sizes metadata
chrom_sizes = pl.read_csv(path_to_chrom_sizes, separator="\t", has_header=False)
chrom_sizes = chrom_sizes.rename({"column_1": "chromosome", "column_2": "size"})
chrom_sizes = chrom_sizes.filter(
    ~(pl.col("chromosome").str.contains("Un") | pl.col("chromosome").str.contains("M") | pl.col("chromosome").str.contains("random"))
)#.filter(pl.col("chromosome").is_in(["chr1", "chr2", "chr3", "chr10", "chr20", "chr5"]))#(["chr1","chr19", "chr20", "chr21"]))
autosomal_chroms = chrom_sizes.filter(~(pl.col("chromosome").str.contains("X") | pl.col("chromosome").str.contains("Y")))["chromosome"].to_list()

outgroup_samples = ["SRR14572114", "PD_0162"]#["PD_0162", "SAMN03275523"]# #"SAMN03275523", 

out_path = "output/ancestral_" + '-'.join(outgroup_samples)
chunk_out_path = f"{out_path}/chunks/"

out_polarizable = [f"{out_path}/{chrom}.polarizable_snps.tsv" for chrom in chrom_sizes["chromosome"].to_list()]


### 447 way
mamm_alignment_data_files = ["output/447way/447way_mammalian.hal", "output/447way/447way_mammalian.nh"]
caljac_ref_fasta = "output/447way/calJac4_masked.fa"
caljac_cactus_input = "output/447way/calJac4_input.txt"
subtree_hal = "output/447way/PrimatesAnc106.hal"
subtree_nh = "output/447way/PrimatesAnc106.nh"
replaced_calJac_hal = "output/447way/replaced_calJac_hal.txt"

out_ancestral_fasta = f"output/ancestral/ancestor.fasta"
out_lifted_snps = [f"output/ancestral/lifted_{chrom}_{config['name']}_snps-in-ref-panel.inverted.bed.gz" for chrom in autosomal_chroms[0:2]]
out_ancestral_loc_vcfs = [f"output/ancestral/{chrom}_{config['name']}_highcov-notchimeric.phased.ancestral_locations.vcf.gz" for chrom in autosomal_chroms[0:2]]
out_ancestral_states_vcfs = [f"output/ancestral/{chrom}_{config['name']}_highcov-notchimeric.phased.ancestral_states.vcf.gz" for chrom in autosomal_chroms[0:2]]
out_popfile =[f"output/ancestral/highcov-notchimeric_{config['name']}_popfile.txt"]
out_sfs = [f"output/ancestral/{chrom}_{config['name']}_subset-cluster-{cluster}.sfs" for chrom in autosomal_chroms[0:2] for cluster in [0,1,2]]
out_sfs_pdf = [f"output/ancestral/plots/{chrom}_{config['name']}_subset-cluster-{cluster}.sfs.pdf" for chrom in autosomal_chroms[0:2] for cluster in [0,1,2]]

out_sift = [f"output/ancestral/sift/{chrom}_{config['name']}_highcov-notchimeric.phased.ancestral_states.sift.allele-counts_pred.tsv" for chrom in autosomal_chroms[0:10]]

out_mafs = [f"output/ancestral/{chrom}_calJac4-ancestor.maf" for chrom in autosomal_chroms[0:2]]

"""
path_zoonomia_meta = "data/meta/zoonomia_spp_metadata.txt"

zoo = pl.read_csv(path_zoonomia_meta, separator="\t")
zoo = zoo.with_columns(pl.col("Species").str.replace(" ", "_").alias("spp_name"))

out_zoo_fa = [f"{out_path}/genomes/{spp_name}.fa" for spp_name in zoo["spp_name"].to_list()]
out_zoo_fa_masked = [fa.replace(".fa", ".fa.masked") for fa in out_zoo_fa]

# Read data/meta/samples_bcram_gvcf.tsv
samples = pl.read_csv(samples_path, separator="\t")
# Ensuring no dup MCC ids
assert samples["mcc_id"].unique().shape[0] == samples["mcc_id"].shape[0]
# only looking at samples with bcrams
samples = samples.filter(pl.col("bcram_path").is_not_null())

# Read other spp
other_spp = pl.read_csv(other_spp_path, separator="\t")
other_spp = other_spp.select(["readset_subjectid", "dataid_datafileurl"]).with_columns(
    pl.col("readset_subjectid").alias("mcc_id"),
    pl.col("dataid_datafileurl").str.replace("file://", "").alias("gvcf_path")
)
samples = pl.concat([samples, other_spp], how="diagonal")

spp_to_mcc = {
    #"Callithrix_kuhlii": "SAMN03275522",
    "Callithrix_geoffroyi": "SAMN03275523",
    "Callithrix_jacchus": "SAMN03275524",
    "Mico_argentatus": "PD_0162",
    #"Mico_humeralifer": "PD_0282"
}

mcc_to_spp = {v: k for k, v in spp_to_mcc.items()}

out_hal = "data/meta/241-mammalian-2020v2.hal"
out_nh = "data/meta/241-mammalian-2020v2.phast-242.nh"

out_fasta = [f"{out_path}/ancestral/{spp}.fasta" for spp in spp_to_mcc.keys()]
"""
out_polarizable = [f"{out_path}/{chrom}.polarizable_snps.merged.sorted.bed.gz" for chrom in chrom_sizes["chromosome"].to_list()]
out_swap_to_polarize = [f"{out_path}/{chrom}.swap_to_polarize.sorted.tsv.gz" for chrom in chrom_sizes["chromosome"].to_list()]
out_unpolarizable = [f"{out_path}/{chrom}.unpolarizable.merged.sorted.bed.gz" for chrom in chrom_sizes["chromosome"].to_list()]


rule all:
    input: out_sfs, out_sfs_pdf, out_sift

checkpoint create_chunks:
    input: path_to_fasta
    output: touch(f"{chunk_out_path}.make_chunks")
    params: chunk_size=100_000_000
    run:
        os.system(f"./scripts/split_genome.sh {params.chunk_size} {input}.fai {chunk_out_path}")


def aggregate_chunks(wildcards, suffix=".polarizable_snps.tsv"):
    checkpoints.create_chunks.get()
    chunk_files = [f for f in os.listdir(chunk_out_path) if (os.path.isfile(os.path.join(chunk_out_path, f)) and (not f.startswith(".")))]
    chunk_prefixes = [re.sub(r"\.bed", "", f) for f in chunk_files]
    filtered_chunk_prefixes = [prefix for prefix in chunk_prefixes if prefix.split("_")[0] in [wildcards.chrom]]
    return [f"{out_path}/{id}{suffix}" for id in filtered_chunk_prefixes]

rule get_outgroups_id_vcf:
    input: path_full_vcf, f"{chunk_out_path}{{id}}.bed"
    output: f"{out_path}/{{id}}.filtered.bcf"
    run:
        # TODO: ensure this is as restrictive as the original filter, but hopefully less strict!
        shell(f"bcftools view -s {','.join(outgroup_samples)} -M 2 -R {input[1]} -e \"FILTER!='PASS'\" {input[0]} -Ob -o {output}")

rule polarizable_snps_in_id:
    input: f"{out_path}/{{id}}.filtered.bcf"
    output: f"{out_path}/{{id}}.polarizable_snps.bed", f"{out_path}/{{id}}.swap_to_polarize.tsv", f"{out_path}/{{id}}.unpolarizable.bed"
    run:
        tmp_path = f"{out_path}/{wildcards.id}.polarizable.bcf.tmp"
        query_path = f"{out_path}/{wildcards.id}.polarizable.bcf.query"
        # SNPs that are het in the outgroups or are missing cannot be polarized
        shell(f"bcftools view -e 'GT[1]=\"het\" || GT[0]=\"het\" || GT[0]=\"mis\" || GT[1]=\"mis\"' {input} -Ob -o {tmp_path}")
        # we don't need extra stuff from the vcf
        shell(f"bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t[%GT\t]\n' {tmp_path} > {query_path}")
        # this script identifies SNPs that are concordant between the two samples and saves to polarizable output; SNPs that are concordant but 1/1 are saved to swap_to_polarize, because REF and ALT need to be swapped
        shell(f"awk -f scripts/identify_polarizable.awk {query_path} {output[0]} {output[1]} {output[2]}")
        # count how many snps are polarizable
        with open(output[0], 'r') as f:
            polarizable_snps_count = sum(1 for line in f)
        with open(output[1], 'r') as f:
            swap_snps_count = sum(1 for line in f)
        # count how many SNPs are in the input BCF
        snp_count_cmd = f"bcftools view -H {input} | wc -l"
        snp_count = int(subprocess.check_output(snp_count_cmd, shell=True).strip())
        print(f"Number of SNPs in input BCF for {wildcards.id}: {snp_count}", flush=True)
        print(f"Number of polarizable SNPs in {wildcards.id}: {polarizable_snps_count}", flush=True)
        print(f"Number of SNPs to swap in {wildcards.id}: {swap_snps_count}", flush=True)
        shell(f"rm {tmp_path} {query_path}")


rule cat_polarizable_snps:
    input: lambda wildcards: aggregate_chunks(wildcards, suffix=".polarizable_snps.bed") 
    output: f"{out_path}/{{chrom}}.polarizable_snps.merged.sorted.bed.gz"
    run:
        cat_file = f"{out_path}/{wildcards.chrom}.polarizable_snps.bed"
        sorted_file = f"{out_path}/{wildcards.chrom}.polarizable_snps.sorted.bed"
        merged_file = f"{out_path}/{wildcards.chrom}.polarizable_snps.merged.sorted.bed"
        shell(f"cat {input} > {cat_file}")
        shell(f"sort-bed --tmpdir /mnt/scratch/rodrigmu --max-mem 64G {cat_file} > {sorted_file}")
        shell(f"bedops --merge {sorted_file} > {merged_file}")
        shell(f"bgzip {merged_file}")
        shell(f"rm {cat_file} {sorted_file}")

rule cat_swap_to_polarize:
    input: lambda wildcards: aggregate_chunks(wildcards, suffix=".swap_to_polarize.tsv")
    output: f"{out_path}/{{chrom}}.swap_to_polarize.sorted.tsv.gz"
    run:
        cat_file = f"{out_path}/{wildcards.chrom}.swap_to_polarize.tsv"
        sorted_file = f"{out_path}/{wildcards.chrom}.swap_to_polarize.sorted.tsv"
        shell(f"cat {input} > {cat_file}")
        shell(f"sort -k1,1 -k2,2n {cat_file} > {sorted_file}")
        shell(f"bgzip {sorted_file}")
        shell(f"tabix -s 1 -b 2 -e 2 {output}")
        shell(f"rm {cat_file}")

rule cat_unpolarizable:
    input: lambda wildcards: aggregate_chunks(wildcards, suffix=".unpolarizable.bed")
    output: f"{out_path}/{{chrom}}.unpolarizable.merged.sorted.bed.gz"
    run:
        cat_file = f"{out_path}/{wildcards.chrom}.unpolarizable.bed"
        sorted_file = f"{out_path}/{wildcards.chrom}.unpolarizable.sorted.bed"
        merged_file = f"{out_path}/{wildcards.chrom}.unpolarizable.merged.sorted.bed"
        shell(f"cat {input} > {cat_file}")
        shell(f"sort-bed --tmpdir /mnt/scratch/rodrigmu --max-mem 64G {cat_file} > {sorted_file}")
        shell(f"bedops --merge {sorted_file} > {merged_file}")
        shell(f"bgzip {merged_file}")
        shell(f"rm {cat_file} {sorted_file}")

# bcftools view -e "GT[1]=\"het\" || GT[0]=\"het\" || GT[0]=\"mis\" || GT[1]=\"mis\"" output/ancestral/chr1_1_1000000.filtered.bcf -Ob -o output/ancestral/chr1_1_1000000.tmp.bcf
# bcftools view -e "GT[1]=\"het\" || GT[0]=\"het\" || GT[0]=\"mis\" || GT[1]=\"mis\"" output/ancestral/chr1_1_1000000.filtered.bcf -Ob -o chr1_1_1000000.tmp.bcf # potentially polarizable SNPs
# bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t[%GT\t]\n' chr1_1_1000000.tmp.bcf > query_chr1_1_1000000.tsv 
# awk '{gsub(/\|/, "/", $5); gsub(/\|/, "/", $6); if ($5 == $6) {print $1 "\t" $2 > "polarizable_snps.tsv"}; if (($5 == $6) && ($5 == "1/1")) {print $1 "\t" $2 > "change_to_alt.tsv"}}' query_chr1_1_1000000.tsv
# bcftools index output/ancestral/chr1_1_1000000.filtered.bcf
# bcftools view -R polarizable_snps.tsv -Ob -o polarizable_snps.bcf output/ancestral/chr1_1_1000000.filtered.bcf
# python3 scripts/swap_ref_alt.py polarizable_snps.bcf change_to_alt.tsv polarized_snps.bcf

rule download_447way_mammalian:
    output: mamm_alignment_data_files
    run:
        shell(f"wget -O {output[0]} https://cgl.gi.ucsc.edu/data/cactus/447-mammalian-2022v1.hal")
        shell(f"wget -O {output[1]} https://cgl.gi.ucsc.edu/data/cactus/447-mammalian-2022v1.nh")
        shell(f"echo \"3a9dbc922f36b149d89d2c6a60244832  {output[0]}\" | md5sum -c -")

rule download_masked_calJac4:
    input: mamm_alignment_data_files[1]
    output: caljac_ref_fasta, caljac_cactus_input
    run:
        gziped_file = output[0]+".gz"
        shell(f"wget -O {gziped_file} https://hgdownload.soe.ucsc.edu/goldenPath/calJac4/bigZips/calJac4.fa.masked.gz")
        shell(f"gunzip {gziped_file}")
        caljac_branch_length = subprocess.check_output(f"nw_distance -m p {input[0]} Callithrix_jacchus", shell=True).decode().strip()
        with open(output[1], "w") as fh:
            print(f"calJac4\t{output[0]}\t{caljac_branch_length}", file=fh)

rule get_hal_subtree:
    input: mamm_alignment_data_files
    output: subtree_hal, subtree_nh
    container: "cactus.sif"
    shell:
        """
        cd /mnt/scratch/rodrigmu/marmoset-analyses
        halExtract --root PrimatesAnc106 {input[0]} {output[0]}
        halStats --tree {output[0]} > {output[1]}
        """

"""

rule prepare_cactus_update:
    input: subtree_hal=subtree_hal, subtree_nh=subtree_nh, cactus_input=caljac_cactus_input
    output: "output/447way/update_commands.tmp.sh"
    container: "cactus.sif"
    resources:
        threads=15
    shell:
        \"""
        cd /mnt/scratch/rodrigmu/marmoset-analyses
        cactus-update-prepare add node {input.subtree_hal} {input.cactus_input} --genome PrimatesAnc232 --outDir ./steps --jobStore ./tmp --cactus-prepare-options \"--defaultCores {resources.threads}\" > {output}
        chmod +x {output}
        \"""

rule edit_cactus_update_commands:
    input: "output/447way/update_commands.tmp.sh"
    output: "output/447way/update_commands.sh"
    run:
        tmp_file = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'file.sh')
        shell(f"sed 's/--realTimeLogging //g' {input} > {tmp_file}")
        shell(f"sed 's/--includeRoot/--includeRoot --configFile .\\/config\\/cactus_config.xml/g' {tmp_file} > {output}")
        shell(f"rm {tmp_file}")

rule execute_cactus_update:
    input: "output/447way/update_commands.sh"
    output: "output/447way/replaced_calJac_hal.txt"
    container: "cactus.sif"
    shell:
        \"""
        cd /mnt/scratch/rodrigmu/marmoset-analyses
        sh {input}
        touch {output}
        \"""
"""

"""
## generated by : /home/cactus/cactus_env/bin/cactus-update-prepare add node output/447way/PrimatesAnc106.hal output/447way/calJac4_input.txt --genome PrimatesAnc232 --outDir ./steps --jobStore ./tmp
## date : 2025-01-10 15:23:32.190473
## cactus commit : 20488aeb80c3ef985034e538b36ad97ed632cad2
## wrapping : /home/cactus/cactus_env/bin/cactus-prepare ./steps/seq_file.in --outDir ./steps --outSeqFile ./steps/seq_file.out --jobStore ./tmp --preprocessBatchSize 1 --outHal ./steps/PrimatesAnc232.hal --cactusOptions '--realTimeLogging --logInfo --retryCount 0'


## Preprocessor
cactus-preprocess ./tmp/2 ./steps/seq_file.in ./steps/seq_file.out --inputNames calJac4 --realTimeLogging --logInfo --retryCount 0  --logFile ./steps/logs/preprocess-calJac4.log

## Alignment

### Round 0
cactus-blast ./tmp/3 ./steps/seq_file.out ./steps/PrimatesAnc232.paf --root PrimatesAnc232 --realTimeLogging True --logInfo --retryCount 0  --logFile ./steps/logs/blast-PrimatesAnc232.log --includeRoot --configFile cactus_config.xml
cactus-align ./tmp/4 ./steps/seq_file.out ./steps/PrimatesAnc232.paf ./steps/PrimatesAnc232.hal --root PrimatesAnc232 --realTimeLogging True --logInfo --retryCount 0  --logFile ./steps/logs/align-PrimatesAnc232.log --includeRoot --configFile cactus_config.xml

## Alignment update
halReplaceGenome --bottomAlignmentFile ./steps/PrimatesAnc232.hal --topAlignmentFile output/447way/PrimatesAnc106.hal output/447way/PrimatesAnc106.hal PrimatesAnc232 --hdf5InMemory

## Alignment validation
halValidate --genome PrimatesAnc232 output/447way/PrimatesAnc106.hal --hdf5InMemory

## cactus-blast, cactus-align --realTimeLogging needs True (but not cactus-preprocess)
## cactus-blast, cactus-align issue with multi-furcations, so I created a new XML that allows multi-furcations

"""

rule add_fourth_column_to_bed:
    input: f"output/refpanel/{{chrom}}_{config['name']}_snps_in_ref_panel.bed"
    output: temp(f"output/refpanel/{{chrom}}_{config['name']}_snps_in_ref_panel.4col.bed")
    run:
        shell(f"awk '{{{{print $0 \"\\t\" $1 \":\" $2 \"-\" $3}}}}' {input} > {output}")


rule liftover_winspp_snps_to_ancestral_coordinates:
    input: snps_bed = f"output/refpanel/{{chrom}}_{config['name']}_snps_in_ref_panel.4col.bed", hal_file = subtree_hal, replaced_hal = "output/447way/replaced_calJac_hal.txt"
    output: f"output/ancestral/lifted_{{chrom}}_{config['name']}_snps-in-ref-panel.bed"
    params:
        ancestor_name = "PrimatesAnc106", # Node below Callimico,
        target_genome = "calJac4"
    container: "cactus.sif"
    shell:
        """
        cd /mnt/scratch/rodrigmu/marmoset-analyses
        halLiftover --bedType 4 {input.hal_file} {params.target_genome} {input.snps_bed} {params.ancestor_name} {output}
        """

rule invert_bed:
    input: f"output/ancestral/lifted_{{chrom}}_{config['name']}_snps-in-ref-panel.bed"
    output: f"output/ancestral/lifted_{{chrom}}_{config['name']}_snps-in-ref-panel.inverted.bed.gz"
    run:
        tmp_file = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'file.bed')
        out_nogz = output[0].replace(".gz", "")
        # halLiftover --bedType 4 carries no strand column; this recovers the orientation of
        # each ancestral contig from the coordinates so the ancestral base can be complemented
        # on minus-strand blocks (see scripts/invert_lifted_bed.py)
        shell(f"python3 scripts/invert_lifted_bed.py {input} {tmp_file}")
        shell(f"sort-bed --tmpdir /mnt/scratch/rodrigmu --max-mem 8G {tmp_file} > {out_nogz}")
        shell(f"bgzip {out_nogz}")
        shell(f"tabix -p bed {output}")
        shell(f"rm {tmp_file}")

rule annotate_vcf_with_ancestral_locations:
    input: vcf = f"output/eagle/{{chrom}}_{config['name']}_highcov-notchimeric.phased.vcf.gz", bed = f"output/ancestral/lifted_{{chrom}}_{config['name']}_snps-in-ref-panel.inverted.bed.gz"
    output: f"output/ancestral/{{chrom}}_{config['name']}_highcov-notchimeric.phased.ancestral_locations.vcf.gz"
    run:
        tmp_conf = os.path.join(tempfile.mkdtemp(dir="/mnt/scratch/rodrigmu/tmp"), 'file.toml')
        with open(tmp_conf, 'w') as fh:
            print("[[annotation]]", file=fh)
            print(f"file=\"{input.bed}\"", file=fh)
            print("columns=[4]", file=fh)
            print("names=[\"ancestral_location\"]", file=fh)
            print("ops=[\"self\"]", file=fh)
        ungz_vcf = output[0].replace(".gz", "")
        shell(f"vcfanno {tmp_conf} {input.vcf} > {ungz_vcf}")
        shell(f"bgzip {ungz_vcf}")
        shell(f"tabix -p vcf {output}")
        #shell(f"rm {tmp_conf}")

rule get_ancestor_fasta:
    input: hal_file = ancient("output/447way/PrimatesAnc106.hal")
    output: "output/ancestral/ancestor.fasta"
    params:
        ancestor_name = "PrimatesAnc106" # Node below Callimico
    container: "cactus.sif"
    shell:
        """
        cd /mnt/scratch/rodrigmu/marmoset-analyses
        hal2fasta {input.hal_file} {params.ancestor_name} > {output}
        """

rule get_ancestor_fasta_index:
    input: "output/ancestral/ancestor.fasta"
    output: "output/ancestral/ancestor.fasta.fxi"
    run:
        shell(f"pyfastx index {input}")

rule add_ancestral_states:
    input: vcf = f"output/ancestral/{{chrom}}_{config['name']}_highcov-notchimeric.phased.ancestral_locations.vcf.gz", fasta = "output/ancestral/ancestor.fasta", fasta_index = "output/ancestral/ancestor.fasta.fxi"
    output: f"output/ancestral/{{chrom}}_{config['name']}_highcov-notchimeric.phased.ancestral_states.vcf.gz"
    run:
        shell(f"python3 scripts/add_ancestral_states.py {input.vcf} {input.fasta} {output}")

rule subset_anc_vcf:
    input:  vcf = f"output/ancestral/{{chrom}}_{config['name']}_highcov-notchimeric.phased.ancestral_states.vcf.gz", samples_path = f"output/refpanel/smc/cluster-{{cluster}}_samples_{config['name']}.txt"
    output: f"output/ancestral/{{chrom}}_{config['name']}_subset-cluster-{{cluster}}.vcf.gz"
    run:
        shell(f"bcftools view -S {input.samples_path} {input.vcf} -Oz -o {output}")

rule get_dadi_1pop_popfile:
    input:
        samples_path = f"output/refpanel/smc/cluster-{{cluster}}_samples_{config['name']}.txt"
    output:
        popfile = f"output/ancestral/cluster-{{cluster}}_{config['name']}_1popfile.txt"
    run:
        df = pl.read_csv(input.samples_path, separator="\t", has_header=False, new_columns=["id"]).with_columns(pl.lit("Pop0").alias("pop"))
        df.select(["id", "pop"]).write_csv(output[0], separator="\t", include_header=False)

rule generate_sfs:
    input: vcf = f"output/ancestral/{{chrom}}_{config['name']}_subset-cluster-{{cluster}}.vcf.gz", popfile = f"output/ancestral/cluster-{{cluster}}_{config['name']}_1popfile.txt"
    output: f"output/ancestral/{{chrom}}_{config['name']}_subset-cluster-{{cluster}}.sfs"
    run:
        pop_str = "Pop0"
        pop_num = len(pl.read_csv(input.popfile, separator="\t", has_header=False, new_columns=["id", "pop"])["id"].to_list())
        proj_str = str((4*pop_num)//5)
        shell(f"dadi-cli GenerateFs --vcf {input.vcf} --pop-info {input.popfile} --pop-ids {pop_str} --polarized --output {output} --projections {proj_str}")


rule plot_sfs:
    input: f"output/ancestral/{{chrom}}_{config['name']}_subset-cluster-{{cluster}}.sfs"
    output: f"output/ancestral/plots/{{chrom}}_{config['name']}_subset-cluster-{{cluster}}.sfs.pdf"
    run:
        shell(f"dadi-cli Plot --fs {input} --output {output}")

## SIFT annotation
rule get_ungz_vcf:
    input: f"output/ancestral/{{chrom}}_{config['name']}_highcov-notchimeric.phased.ancestral_states.vcf.gz"
    output: temp(f"output/ancestral/{{chrom}}_{config['name']}_highcov-notchimeric.phased.ancestral_states.vcf")
    run:
        shell(f"bcftools view {input[0]} -Ov -o {output}")

rule annotate_with_sift:
    input: vcf = f"output/ancestral/{{chrom}}_{config['name']}_highcov-notchimeric.phased.ancestral_states.vcf"
    output: temp(f"output/ancestral/sift/{{chrom}}_{config['name']}_highcov-notchimeric.phased.ancestral_states.sift.vcf.gz")
    run:
        out_folder = "/".join(output[0].split("/")[:-1])
        out_fname = output[0].replace(".sift.vcf.gz", "_SIFTpredictions.vcf")
        shell(f"java -jar SIFT4G_Annotator.jar -c -i {input[0]} -d ./SIFT4G_Create_Genomic_DB/calJac4_sift/calJac4/ -r {out_folder}")
        shell(f"bcftools view -Oz -o {output[0]} {out_fname}")
        shell(f"tabix -p vcf {output[0]}")

rule get_annot_counts:
    input: vcf = f"output/ancestral/sift/{{chrom}}_{config['name']}_highcov-notchimeric.phased.ancestral_states.sift.vcf.gz"
    output: f"output/ancestral/sift/{{chrom}}_{config['name']}_highcov-notchimeric.phased.ancestral_states.sift.allele-counts_pred.tsv"
    run:
        out_root = output[0].replace("pred.tsv", "")
        # Not polarized: SIFT scores ALT against calJac4, so count ALT dosage to keep score and count coherent.
        shell(f"python scripts/count_alleles_by_annotation.py {input[0]} {out_root} {wildcards.chrom}")

"""
rule download_241mammalian_nh:
    output: out_nh
    run:
        shell(f"wget -O {output} https://cgl.gi.ucsc.edu/data/cactus/241-mammalian-2020v2.phast-242.nh")

rule get_nh_subtree:
    input: out_nh
    output: "data/meta/zoo.tree"
    params:
    run:
        nodes = ["Callithrix_jacchus"] + zoo["spp_name"].to_list()
        nodes_str = " ".join(nodes)
        shell(f"nw_prune -v {input} {nodes_str} > {output}")

rule download_zoo_genomes:
    output: "output/genomes/{spp_name}.fa"
    run:
        url = zoo.filter(pl.col("spp_name") == wildcards.spp_name)["url_reference"].to_list()[0]
        shell(f"wget -O {output}.gz {url}")
        shell(f"gunzip {output}.gz")

rule repeat_mask:
    input: "output/genomes/{spp_name}.fa"
    output: "output/genomes/{spp_name}.fa.masked"
    container: "docker://dfam/tetools:latest"
    resources:
        threads = 10
    shell:
        \"\"\"
        cd /mnt/scratch/rodrigmu/marmoset-analyses
        echo "Current working directory: $(pwd)"
        RepeatMasker -qq -pa {resources.threads} -species Platyrrhini -xsmall -a -gff -u {input}
        \"\"\"

rule generate_cactus_input:
    input: "data/meta/zoo.tree", expand("output/genomes/{spp_name}.fa.masked", spp_name=zoo["spp_name"].to_list()), "data/ref/calJac4.fa"
    output: "output/genomes/seqfile.txt"
    run:
        spp_names = zoo["spp_name"].to_list() + ["*Callithrix_jacchus"]
        shell(f"rm -f {output}")
        shell(f"cat {input[0]} > {output}")
        for spp, path in zip(spp_names, input[1:]):
            shell(f"echo {spp} {path} >> {output}")

rule run_cactus:
    input: "output/genomes/seqfile.txt"
    output: "output/genomes/platyrrhini.hal"
    run:
        shell(f"cactus ./js {input} {output}")


rule download_calJac_genomes:
    output: "output/genomes/calJac4.fa", "output/genomes/ASM275486v1.fa"
    run:
        shell("wget -O tmp1.fa.gz https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/009/663/435/GCF_009663435.1_Callithrix_jacchus_cj1700_1.1/GCF_009663435.1_Callithrix_jacchus_cj1700_1.1_genomic.fna.gz")
        shell("wget -O tmp2.fa.gz https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/002/754/865/GCA_002754865.1_ASM275486v1/GCA_002754865.1_ASM275486v1_genomic.fna.gz")
        shell(f"gunzip -c tmp1.fa.gz > {output[0]}")
        shell(f"gunzip -c tmp2.fa.gz > {output[1]}")
        shell(f"rm tmp1.fa.gz tmp2.fa.gz")

rule align_calJac_genomes:
    input: "output/genomes/calJac4.fa", "output/genomes/ASM275486v1.fa"
    output: "output/genomes/calJac4_to_ASM275486v1.axt"
    run:
        shell(f"lastz {input[0]}[multiple] {input[1]}[multiple] --format=axt > {output}")

rule create_chains:
    input: "output/genomes/calJac4_to_ASM275486v1.axt", "output/genomes/calJac4.fa", "output/genomes/ASM275486v1.fa"
    output: "output/genomes/calJac4_to_ASM275486v1.chain"
    run:
        shell(f"axtChain -linearGap=medium {input[0]} {input[1]} {input[2]} {output}")

rule net_chains:
    input: "output/genomes/calJac4_to_ASM275486v1.chain", "output/genomes/calJac4.fa", "output/genomes/ASM275486v1.fa"
    output: "output/genomes/calJac4_to_ASM275486v1.net"
    run:
        shell(f"chainNet {input[0]} {input[1]} {input[2]} stdout /dev/null | netSyntenic stdin {output}")

rule generate_chain_file:
    input: "output/genomes/calJac4_to_ASM275486v1.net", "output/genomes/calJac4_to_ASM275486v1.chain"
    output: "output/genomes/calJac4_to_ASM275486v1.over.chain"
    run:
        shell(f"netChainSubset {input[0]} {input[1]} stdout | chainSort stdin {output}")

rule get_241_way_alignment:
    output: out_hal
    run:
        shell(f"curl -C - -o {output} https://cgl.gi.ucsc.edu/data/cactus/241-mammalian-2020v2.hal")

rule get_vcf:
    input: path_full_vcf
    output: "output/ancestral/chr1_joint_spp.vcf.gz"
    run:
        chrom = "chr1"
        samples = ",".join(spp_to_mcc.values())
        shell(f"bcftools view -s {samples} -r {chrom}:1-100000 -e \"TYPE!='snp' | QD < 2 | FS >60 | MQ < 40 | SOR > 3 | ReadPosRankSum < -8.0 | MQRankSum < -12.5\" {input} | bcftools filter -e \"GT[*]='mis' | GT[*]='het'\" -Oz -o {output}") # | FMT/DP <= 8 | FMT/DP >= 48 | QD < 2 | FS >60 | MQ < 40 | SOR > 3 | ReadPosRankSum < -8.0 | MQRankSum < -12.5 | FMT/GQ<20
''
rule get_newick_subtree:
    input: "data/meta/science.abn7829_data_s3.nw.tree"
    output: "data/meta/subtree.tree"
    params:
    run:
        nodes = ["Callithrix_jacchus", "Callithrix_kuhlii", "Callithrix_geoffroyi", "Mico_argentatus", "Mico_humeralifer"]
        nodes_str = " ".join(nodes)
        shell(f"nw_prune -v {input} {nodes_str} > {output}")

rule bcftools_to_fasta:
    input: lambda wildcards: get_element_from_df(spp_to_mcc[wildcards.spp], samples, target_col="gvcf_path")
    output: "output/ancestral/{spp}.fasta"
    run:
        shell(f"bcftools consensus -i 'TYPE=\"snp\"' --iupac-codes --fasta-ref {ref_fasta} {input} > {output}")

rule concat_fasta:
    input: expand("output/ancestral/{spp}.fasta", spp=spp_to_mcc.keys())
    output: "output/ancestral/concat.fasta"
    run:
        shell(f"cat {input} > {output}")

rule anc_reconstruction:
    input: "output/ancestral/concat.fasta", "output/meta/data/meta/subtree.tree"
    output: "output/ancestral/concat.fasta"
    run:
        shell(f"raxml-ng --ancestral --msa {input[0]} --tree {input[1]} --model HKY --prefix ASR")
"""
