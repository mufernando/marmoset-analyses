#!/usr/bin/env python
#
# Thom Nelson's adaptation of Tomaz Berisa's script to convert plink clustered allele frequencies to treemix format
#   (https://bitbucket.org/nygcresearch/treemix/downloads/)
# Optimized using Polars for improved performance
#

import sys
import pandas as pd
import polars as pl

if len(sys.argv) != 3:
    sys.stderr.write("\nUsage: plink2treemix.py plink.frq.strat outfile\n")
    sys.exit(1)

plink_freq_file = sys.argv[1]
out_file = sys.argv[2]

try:
    # Read the file using pandas with delim_whitespace=True
    pandas_df = pd.read_csv(plink_freq_file, delim_whitespace=True)
    
    # Convert pandas DataFrame to polars DataFrame
    freq_df = pl.from_pandas(pandas_df)
    del pandas_df
except Exception as e:
    sys.stderr.write(f"Error reading file: {e}\n")
    sys.exit(1)

snp_IDs = freq_df["SNP"].unique()
pop_IDs = freq_df["CLST"].unique()
nsnps = len(snp_IDs)
npops = len(pop_IDs)

sys.stderr.write(f"SNPs in file: {nsnps}\n")
sys.stderr.write(f"Populations in input (n = {npops}):\n")
for pop in pop_IDs:
    sys.stderr.write(f"  {pop}\n")


wide_df = freq_df.select("SNP", "CLST", "NCHROBS", "MAC").pivot(values=["MAC","NCHROBS"], index=["SNP"], on="CLST")
new_df = freq_df.select(["SNP"])
for pop in pop_IDs:
    mac_col = f"MAC_{pop}"
    nchrobs_col = f"NCHROBS_{pop}"
    combined_col = f"combined_{pop}"
    # Add a new column with the difference
    wide_df = wide_df.with_columns(
        ((pl.col(nchrobs_col) - pl.col(mac_col)).cast(pl.Utf8) + "," + pl.col(mac_col).cast(pl.Utf8))# major allele frequency, minor allele frequency
        .alias(combined_col)
    )

wide_df = wide_df.select(pl.col("^combined_.*$"), "SNP")
rename_dict = {col: col.replace("combined_", "") for col in wide_df.columns if col.startswith("combined_")}

# Rename the columns
wide_df = wide_df.rename(rename_dict)
wide_df = wide_df.drop("SNP")

wide_df.write_csv(out_file, separator=" ")
