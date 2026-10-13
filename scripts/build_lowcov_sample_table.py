#!/usr/bin/env python
"""Build the low-coverage (NEX / Joanna) sample table.

Joins, for every low-coverage sample:
  * NEX sequencing id           <- data/meta/joanna_metadata.tsv  (seq_id)
  * BJT/cpe collection id       <- data/meta/joanna_metadata.tsv  (sample_id)
  * species, sex, origin        <- data/meta/joanna_metadata.tsv
  * city / state / country      <- parsed from joanna_metadata.tsv full_location
  * label (J_SE, J_NE, ...)     <- data/meta/joanna_metadata.tsv  (spp_loc)
  * mean depth                  <- data/meta/joanna_mean_covs.tsv (PRIME-seq
                                   "WGS Metrics, Non-Zero Coverage / Mean Coverage",
                                   the same column angsd.smk uses to pick the
                                   downsampling fraction)
  * membership flags for the analyses these samples feed into.

Usage (from the repo root, in the `marmoset` env):
    python scripts/build_lowcov_sample_table.py

Writes output/meta/lowcov_samples_table.tsv and .md
"""
import os
import re
import polars as pl

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(REPO)

PATH_META = "data/meta/joanna_metadata.tsv"
PATH_COVS = "data/meta/joanna_mean_covs.tsv"
PATH_ANGSD_BAMS = "output/angsd_newest/bam/bam_list.txt"
PATH_JOANNA2_PANEL = "output/mcc-refpanel-and-joanna2/vcfs/samples_mcc-refpanel-and-joanna2.tsv"
OUT_TSV = "output/meta/lowcov_samples_table.tsv"
OUT_MD = "output/meta/lowcov_samples_table.md"

# Brazilian state abbreviations that appear in full_location
STATES = {
    "MG": "Minas Gerais",
    "SP": "Sao Paulo",
    "RJ": "Rio de Janeiro",
    "ES": "Espirito Santo",
    "PE": "Pernambuco",
    "DF": "Distrito Federal",
    "BA": "Bahia",
    "GO": "Goias",
    "RN": "Rio Grande do Norte",
    "PB": "Paraiba",
    "SE": "Sergipe",
    "AL": "Alagoas",
    "CE": "Ceara",
    "PI": "Piaui",
    "MA": "Maranhao",
    "TO": "Tocantins",
}


def norm_nex(s):
    """The joanna2 panel VCF spells the NEX ids with an underscore."""
    return re.sub(r"^(NEX\d)_", r"\1-", str(s).strip())


def split_location(full_location):
    """'Guarulhos Municipal Zoo, Guarulhos, SP' -> (institution, city, state).

    full_location is a comma-separated list ending in the 2-letter state code.
    Anything before the city is the holding institution (captive animals only).
    """
    parts = [p.strip() for p in str(full_location).strip().strip('"').split(",")]
    state_abbr = parts[-1] if parts[-1] in STATES else ""
    city = parts[-2] if state_abbr and len(parts) >= 2 else (parts[-1] if parts else "")
    institution = ", ".join(parts[:-2]) if state_abbr and len(parts) > 2 else ""
    return institution, city, STATES.get(state_abbr, state_abbr), state_abbr


def read_id_list(path, transform=lambda x: x):
    if not os.path.exists(path):
        print(f"WARNING: missing {path}; the corresponding flag will be all-False")
        return set()
    with open(path) as fh:
        return {transform(l.strip().split("\t")[0]) for l in fh if l.strip()}


# ---- metadata -------------------------------------------------------------
meta = (
    pl.read_csv(PATH_META, separator="\t", quote_char='"')
    .with_columns(pl.col(pl.String).str.strip_chars())      # file has CRLF endings
    .with_columns(pl.col("seq_id").map_elements(norm_nex, return_dtype=pl.String))
)

# ---- mean depth -----------------------------------------------------------
covs = (
    pl.read_csv(PATH_COVS, separator="\t", quote_char='"')
    .filter(
        (pl.col("Category") == "WGS Metrics, Non-Zero Coverage")
        & (pl.col("Metric Name") == "Mean Coverage")
    )
    .select(
        pl.col("Readset").str.strip_chars().map_elements(norm_nex, return_dtype=pl.String).alias("seq_id"),
        pl.col("Metric Value").cast(pl.Float64).round(2).alias("mean_depth"),
    )
)

# ---- which analyses each sample is used in --------------------------------
angsd = read_id_list(PATH_ANGSD_BAMS, lambda p: norm_nex(os.path.basename(p).replace(".cram", "")))
joanna2 = read_id_list(PATH_JOANNA2_PANEL, norm_nex)

df = (
    meta.join(covs, on="seq_id", how="left")
    .with_columns(
        pl.col("full_location")
        .map_elements(
            lambda s: dict(zip(["institution", "city", "state", "state_abbr"], split_location(s))),
            return_dtype=pl.Struct(
                {"institution": pl.String, "city": pl.String, "state": pl.String, "state_abbr": pl.String}
            ),
        )
        .alias("_loc")
    )
    .unnest("_loc")
    .with_columns(pl.lit("Brazil").alias("country"))
    .with_columns(
        pl.col("seq_id").is_in(angsd).alias("in_angsd"),
        pl.col("seq_id").is_in(joanna2).alias("in_joanna2_panel"),
    )
    .select(
        pl.col("seq_id").alias("nex_id"),
        pl.col("sample_id").alias("collection_id"),
        pl.col("spp_id").alias("species"),
        pl.col("spp_loc").alias("label"),
        "sex",
        "origin",
        "institution",
        "city",
        "state",
        "state_abbr",
        "country",
        "mean_depth",
        "in_angsd",
        "in_joanna2_panel",
    )
    .sort(["label", "nex_id"])
)

assert df["mean_depth"].null_count() == 0, (
    f"no mean depth for: {df.filter(pl.col('mean_depth').is_null())['nex_id'].to_list()}"
)
assert df["nex_id"].n_unique() == len(df), "duplicate NEX ids"

os.makedirs(os.path.dirname(OUT_TSV), exist_ok=True)
df.write_csv(OUT_TSV, separator="\t")

# markdown version, for pasting into a manuscript/README
cols = ["nex_id", "collection_id", "species", "label", "sex", "origin", "city", "state", "country", "mean_depth"]
md = df.select(cols)
with open(OUT_MD, "w") as fh:
    fh.write("| " + " | ".join(cols) + " |\n")
    fh.write("|" + "|".join(["---"] * len(cols)) + "|\n")
    for row in md.iter_rows():
        fh.write("| " + " | ".join("" if v is None else str(v) for v in row) + " |\n")

with pl.Config(tbl_rows=-1, tbl_cols=-1, fmt_str_lengths=40, tbl_width_chars=250):
    print(md)
print(f"\nn = {len(df)} low-coverage samples; "
      f"mean depth {df['mean_depth'].min():.2f}-{df['mean_depth'].max():.2f}x "
      f"(median {df['mean_depth'].median():.2f}x)")
print(df.group_by("label").agg(pl.len().alias("n"), pl.col("mean_depth").mean().round(2)).sort("label"))
print(f"\nwrote {OUT_TSV}\nwrote {OUT_MD}")
