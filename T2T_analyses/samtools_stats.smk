import polars as pl

out_stats_path = "/home/users/rodrigmu/mprojects/marmoset-analyses/T2T_analyses/out_stats/"
t2t_ref_path = "/home/groups/ConradLab/primeseq/@files/.referenceLibraries/257/257_calJac240_pri.fasta.gz"
caljac4_ref_path = "/home/groups/prime-seq/production/Shared/@files/.referenceLibraries/196/196_calJac4.fasta.gz"

caljac4_df = pl.read_csv("cram_paths_calJac4.tsv", separator="\t")\
    .with_columns(cram_path = pl.col("Data File Url").str.replace("file://", ""))\
    .with_columns(out_stats_path = out_stats_path+pl.col("Subject Id")+"_calJac4.stats")
caljac4_df.head()

t2t_df = pl.read_csv("cram_paths_T2T.tsv", separator="\t")
t2t_df = t2t_df.with_columns(cram_path = pl.col("Data File Url").str.replace("file://", ""))
t2t_df = t2t_df.with_columns(out_stats_path = out_stats_path+pl.col("Subject Id")+"_T2T.stats")
t2t_df.head()

assert set(t2t_df["Subject Id"].to_list()) == set(caljac4_df["Subject Id"].to_list())

caljac4_dict = {f"{row['Subject Id']}_calJac4": row["cram_path"] for row in caljac4_df.iter_rows(named=True)}
t2t_dict = {f"{row['Subject Id']}_T2T": row["cram_path"] for row in t2t_df.iter_rows(named=True)}

out_dict = {**caljac4_dict, **t2t_dict}
out_dict

out_stats = caljac4_df["out_stats_path"].to_list() + t2t_df["out_stats_path"].to_list()
out_parsed_stats = [path.replace(".stats", ".csv") for path in out_stats]
out_concat = ["out_stats/all-samples_samtools-stats.csv"]

rule all:
    input: out_stats, out_parsed_stats, out_concat

rule convert_cram_to_bam:
    # because samtools stats does not accept the reference path and the links to the fasta are broken in the crams
    input: lambda wildcards: out_dict[f"{wildcards.subject}_{wildcards.genome}"]
    output: temp("bams/{subject}_{genome}.bam")
    params: ref_path = lambda wildcards: t2t_ref_path if wildcards.genome == "T2T" else caljac4_ref_path
    shell:
        """
        samtools view -T {params.ref_path} -b {input} -o {output}
        """

rule samtools_stats:
    input: "bams/{subject}_{genome}.bam"
    output: f"{out_stats_path}{{subject}}_{{genome}}.stats"
    shell: 
        """
        samtools stats {input} > {output}
        """

rule parse_samtools_stats:
    input: f"{out_stats_path}{{subject}}_{{genome}}.stats"
    output: f"{out_stats_path}{{subject}}_{{genome}}.csv"
    run:
        filepath = input[0]
        outpath = output[0]
        sample, genome = os.path.basename(filepath).split(".")[0].split("_")
        stats = {}
        with open(filepath) as f:
            for line in f:
                if line.startswith("SN"):
                    parts = line.strip().split("\t")[1:]  # remove SN, keep field and value
                    if len(parts) >= 2:
                        key = parts[0].rstrip(":").strip()
                        value = parts[1].strip()
                        try:
                            value = float(value) if '.' in value or 'e' in value.lower() else int(value)
                        except ValueError:
                            pass
                        stats[key] = value
        stats["sample"] = sample
        stats["genome"] = genome
        schema = {key: pl.Float64() for key in stats.keys()}
        schema["sample"] = pl.Utf8()
        schema["genome"] = pl.Utf8()
        df = pl.DataFrame([stats], schema=schema)
        df.write_csv(outpath, separator="\t")

rule concatenate_samtools_stats:
    input: out_parsed_stats
    output: "out_stats/all-samples_samtools-stats.csv"
    run:
        df = pl.scan_csv(input[:], separator="\t").collect()
        df.write_csv(output[0], separator="\t")