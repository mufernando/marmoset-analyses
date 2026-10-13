#!/usr/bin/env python
"""Build the table of the 5 public SAMN samples carried in the joint VCF.

These are NCBI BioSample accessions for public marmoset WGS that was re-processed
through the PRIME-seq pipeline alongside the MCC colony animals.  They are two
things under one label: a C. jacchus trio (DNM analysis) and two non-jacchus
sister-species outgroups.

Sources, all in-repo:
  * the 5 ids            <- output/ssets/samn_samples_{N}.txt, cross-checked
                            against output/vcfs/samples_{N}.tsv
  * species code         <- data/meta/recoded_demo.tsv (recoded_source: calJac/calGeo/calKuh)
  * sample type, CRAM    <- data/meta/samples_bcram_gvcf.tsv
  * SRA run accession    <- parsed from the PRIME-seq CRAM path (.../SRR*_1/Alignment/...);
                            the table's own sra_accession column is empty for these rows
  * mean depth           <- mean_depth_all.tsv (chrom == "all")
  * trio role            <- output/meta/dnm_good_trios.tsv
  * membership flags     <- the ssets / mosdepth / refpanel lists and config/mcc_and_t2t.yaml

Usage (from the repo root, in the `marmoset` env):
    python scripts/build_samn_sample_table.py

Writes output/meta/samn_samples_table.tsv and .md
"""
import os
import re
import polars as pl

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(REPO)

N = "mcc-838-fixed"

PATH_SAMN = f"output/ssets/samn_samples_{N}.txt"
PATH_VCF_SAMPLES = f"output/vcfs/samples_{N}.tsv"
PATH_DEMO = "data/meta/recoded_demo.tsv"
PATH_BCRAMS = "data/meta/samples_bcram_gvcf.tsv"
PATH_DEPTH = "mean_depth_all.tsv"
PATH_TRIOS = "output/meta/dnm_good_trios.tsv"
PATH_SISTER = f"output/ssets/sister-species_samples_{N}.txt"
PATH_HIGHCOV = f"output/mosdepth/high_coverage_samples_{N}.txt"
PATH_REFPANEL = f"output/ssets/highcov_notchimeric_samples_{N}.txt"
PATH_UNRELATED = f"output/refpanel/unrelated-samples_{N}.txt"
PATH_T2T_CONFIG = "config/mcc_and_t2t.yaml"

OUT_TSV = "output/meta/samn_samples_table.tsv"
OUT_MD = "output/meta/samn_samples_table.md"

# recoded_demo.tsv only carries the 6-letter code; the binomials are the ones
# spelled out in polarize.smk's spp_to_mcc map (kuhlii is commented out there,
# but the code is unambiguous).
SPECIES_BINOMIAL = {
    "calJac": "Callithrix jacchus",
    "calGeo": "Callithrix geoffroyi",
    "calKuh": "Callithrix kuhlii",
}


def read_id_list(path):
    if not os.path.exists(path):
        print(f"WARNING: missing {path}; the corresponding flag will be all-False")
        return set()
    with open(path) as fh:
        return {l.strip().split("\t")[0] for l in fh if l.strip()}


def parse_sra_run(cram_path):
    """PRIME-seq lays alignments out under .../<SRR accession>_1/Alignment/<file>.cram"""
    m = re.search(r"/([SED]RR\d+)_\d+/Alignment/", str(cram_path))
    return m.group(1) if m else ""


def read_t2t_removed(path):
    """remove_samples: ["NEX1-10", ..., "SAMN03275522", ...] -- read without a yaml dep."""
    if not os.path.exists(path):
        return set()
    with open(path) as fh:
        for line in fh:
            if line.strip().startswith("remove_samples:"):
                return set(re.findall(r'["\']([^"\']+)["\']', line))
    return set()


# ---- the five ids ---------------------------------------------------------
samn = sorted(read_id_list(PATH_SAMN))
assert samn, f"no ids in {PATH_SAMN}"
in_vcf = read_id_list(PATH_VCF_SAMPLES)
missing = [s for s in samn if s not in in_vcf]
assert not missing, f"SAMN ids absent from the joint VCF sample list: {missing}"

# ---- species --------------------------------------------------------------
demo = pl.read_csv(PATH_DEMO, separator="\t", infer_schema_length=100000)
species_code = dict(zip(demo["id"].to_list(), demo["recoded_source"].to_list()))

# ---- sample type + CRAM path (and the SRA run parsed out of it) -----------
# infer_schema_length=0 -> everything stays a string; the file has quoted
# multi-line description fields that otherwise confuse type inference.
bcrams = (
    pl.read_csv(PATH_BCRAMS, separator="\t", quote_char='"', infer_schema_length=0)
    .filter(pl.col("mcc_id").is_in(samn))
    .select("mcc_id", "readset_sampletype", "bcram_path")
)
sample_type = dict(zip(bcrams["mcc_id"].to_list(), bcrams["readset_sampletype"].to_list()))
cram = dict(zip(bcrams["mcc_id"].to_list(), bcrams["bcram_path"].to_list()))

# ---- genome-wide mean depth ----------------------------------------------
depth = (
    pl.read_csv(PATH_DEPTH, separator="\t")
    .filter(pl.col("chrom") == "all")
    .select("sample", "overall_mean_depth")
)
mean_depth = dict(zip(depth["sample"].to_list(), depth["overall_mean_depth"].to_list()))

# ---- trio role ------------------------------------------------------------
role = {}
if os.path.exists(PATH_TRIOS):
    trios = pl.read_csv(PATH_TRIOS, separator="\t")
    for r in trios.iter_rows(named=True):
        if r["PROBAND"] in samn:
            role[r["PROBAND"]] = "proband"
            if r.get("sire"):
                role[r["sire"]] = "sire"
            if r.get("dam"):
                role[r["dam"]] = "dam"
else:
    print(f"WARNING: missing {PATH_TRIOS}; trio_role will be empty")

# ---- membership flags -----------------------------------------------------
sister = read_id_list(PATH_SISTER)
highcov = read_id_list(PATH_HIGHCOV)
refpanel = read_id_list(PATH_REFPANEL)
unrelated = read_id_list(PATH_UNRELATED)
t2t_removed = read_t2t_removed(PATH_T2T_CONFIG)

rows = []
for s in samn:
    code = species_code.get(s, "")
    rows.append({
        "biosample":        s,
        "species_code":     code,
        "species":          SPECIES_BINOMIAL.get(code, ""),
        "sra_run":          parse_sra_run(cram.get(s, "")),
        "sample_type":      sample_type.get(s, ""),
        "mean_depth":       mean_depth.get(s),
        "trio_role":        role.get(s, ""),
        "sister_species_outgroup": s in sister,
        "high_coverage":    s in highcov,
        "in_mcc838_vcf":    s in in_vcf,
        "ref_panel":        s in refpanel,
        "unrelated_highcov": s in unrelated,
        "removed_from_t2t_panel": s in t2t_removed,
        "cram_path":        cram.get(s, ""),
    })

# jacchus trio first (proband, sire, dam), then the outgroups
role_order = {"proband": 0, "sire": 1, "dam": 2, "": 3}
df = pl.DataFrame(rows).sort(
    [pl.col("trio_role").replace_strict(role_order, default=3), pl.col("biosample")]
)

assert df["species"].str.len_chars().min() > 0, (
    f"unmapped species code(s): {df.filter(pl.col('species') == '')['species_code'].to_list()}"
)
assert df["mean_depth"].null_count() == 0, (
    f"no mean depth for: {df.filter(pl.col('mean_depth').is_null())['biosample'].to_list()}"
)

os.makedirs(os.path.dirname(OUT_TSV), exist_ok=True)
df.write_csv(OUT_TSV, separator="\t")

cols = ["biosample", "species_code", "species", "sra_run", "sample_type", "mean_depth",
        "trio_role", "sister_species_outgroup", "high_coverage"]
md = df.select(cols)
with open(OUT_MD, "w") as fh:
    fh.write("| " + " | ".join(cols) + " |\n")
    fh.write("|" + "|".join(["---"] * len(cols)) + "|\n")
    for row in md.iter_rows():
        fh.write("| " + " | ".join("" if v is None else str(v) for v in row) + " |\n")

with pl.Config(tbl_rows=-1, tbl_cols=-1, fmt_str_lengths=40, tbl_width_chars=220):
    print(md)
print(f"\nn = {len(df)}; "
      f"{df.filter(pl.col('trio_role') != '').height} in the C. jacchus DNM trio, "
      f"{df['sister_species_outgroup'].sum()} sister-species outgroups")
print(f"\nwrote {OUT_TSV}\nwrote {OUT_MD}")
