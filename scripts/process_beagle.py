import polars as pl
import argparse
import gzip
import os
import shutil
import tempfile
from dataclasses import dataclass
import time

@dataclass(frozen=True)
class BeagleColumns:
    names: tuple[str, ...] 

    def unique_cols(self, suffix: str = "_G") -> list[str]:
        # sampA_G1 sampA_G2 sampA_G3 ...
        return ['marker', 'allele1', 'allele2'] + [f"{s}{suffix}{i}" for s in self.names for i in (1, 2, 3)]

    def repeated_cols(self) -> list[str]:
        # sampA sampA sampA sampB sampB sampB ...
        return ['marker', 'allele1', 'allele2'] + [s for s in self.names for _ in (1, 2, 3)]

    @classmethod
    def from_beagle_file(cls, beagle_file: str) -> "BeagleColumns":
        # header_cols includes repeated sample names (no _G suffix)
        # e.g. marker allele1 allele2 sampA sampA sampA sampB sampB sampbB
        header_cols = get_colnames_from_file(beagle_file)
        assert header_cols[:3] == ['marker', 'allele1', 'allele2'], "Header must start with marker, allele1, and allele2."
        sample_cols = header_cols[3:]
        assert len(sample_cols) % 3 == 0
        names = sample_cols[::3]
        assert all(sample_cols[i:i+3] == [n, n, n] for i, n in zip(range(0, len(sample_cols), 3), names)) # ensuring that each sample name appears exactly three times
        return cls(tuple(names))
    
    @classmethod
    def from_sample_file(cls, sample_file: str) -> "BeagleColumns":
        names = read_sample_file(sample_file)
        return cls(tuple(names))

def get_colnames_from_file(file, sep='\t'):
    opener = gzip.open if str(file).endswith(".gz") else open
    with opener(file, 'rt') as fh:
        header = fh.readline()
        return header.rstrip("\n").split(sep)

def read_sample_file(sample_file: str) -> list[str]:
    with open(sample_file, 'r') as fh:
        return [line.rstrip("\n") for line in fh]


def main():
    start_time = time.time()
    parser = argparse.ArgumentParser(description='Manipulates BEAGLE genotype likelihood files. Rename samples, subset samples, and thin sites.')
    parser.add_argument('output_file', type=str, help='Processed BEAGLE output file')
    parser.add_argument('beagle_files', type=str, nargs='+', help='Genotype likelihood files from Beagle. If more than one file is given, they will be concatenated and processed together (assuming the samples are in the same order in each file).')
    parser.add_argument('--rename_samples', type=str, help='File containing new sample names. Expects a file with one column of new sample names, as the same order as the samples in the BEAGLE file.')
    parser.add_argument('--subset_samples', type=str, help='File containing subset samples to include in the output. Expects a file with one column of sample names (as they appear in the header of the BEAGLE file).')
    parser.add_argument('--thin_proportion', type=float, default=1.0, help='Proportion of sites to thin. Default: 1.0 (no thinning).')
    parser.add_argument('--random_seed', type=int, default=None, help='Random seed for thinning. Default: None (no random seed).')
    parser.add_argument('--verbose', action='store_true', help='Print verbose output.')
    args = parser.parse_args()

    if args.random_seed is not None:
        pl.set_random_seed(args.random_seed)
    
    if args.verbose:
        print(f"Processing BEAGLE files...")
        print(f"\tInput files: {args.beagle_files}")
        print(f"\tOutput file: {args.output_file}")
        print(f"\tRename samples: {args.rename_samples}")
        print(f"\tSubset samples: {args.subset_samples}")
        print(f"\tThin proportion: {args.thin_proportion}")
        print(f"\tRandom seed: {args.random_seed}")
        print(f"\tVerbose: {args.verbose}")

    input_files = args.beagle_files

    cols_list = [get_colnames_from_file(file) for file in input_files]
    if not all(cols == cols_list[0] for cols in cols_list):
        raise ValueError("All files must have the same header (same samples in the same order).")

    beagle_columns = BeagleColumns.from_beagle_file(input_files[0])

    if args.rename_samples:
        if args.verbose:
            print(f"[TIME: {time.time() - start_time:.2f}s] Renaming samples...")
        new_beagle_columns = BeagleColumns.from_sample_file(args.rename_samples)
        if len(new_beagle_columns.names) != len(beagle_columns.names):
            raise ValueError("The number of new sample names must match the number of original sample names.")
        beagle_columns = new_beagle_columns

    if args.verbose:
        print(f"[TIME: {time.time() - start_time:.2f}s] Scanning input files...")
    # Lazy scanning of the input files. Notice no header is assumed, but we need to skip the header line of each file.
    lf = pl.scan_csv(
        input_files,
        separator='\t',
        has_header=False,
        skip_rows=1,
        new_columns=beagle_columns.unique_cols(),
    )
    if args.verbose:
        print(f"[TIME: {time.time() - start_time:.2f}s] Prepared lazy scan for {len(input_files)} input files.")

    if args.subset_samples:
        new_beagle_columns = BeagleColumns.from_sample_file(args.subset_samples)
        if not set(new_beagle_columns.names).issubset(beagle_columns.names):
            raise ValueError("The number of new sample names must be less than or equal to the number of original sample names.")
        if args.verbose:
            print(f"[TIME: {time.time() - start_time:.2f}s] Subsetting samples to {len(new_beagle_columns.names)} samples.")
        lf = lf.select(new_beagle_columns.unique_cols())
        beagle_columns = new_beagle_columns

    if args.thin_proportion < 1.0:
        if not (0.0 < args.thin_proportion <= 1.0):
            raise ValueError("--thin_proportion must be in (0, 1].")

        # Streaming-friendly thinning: keep every Nth row (deterministic, order-preserving).
        # For example, thin_proportion=0.01 -> step=100 -> keep ~1% of sites.
        step = max(1, int(round(1.0 / args.thin_proportion)))
        offset = (args.random_seed or 0) % step
        if args.verbose:
            print(f"[TIME: {time.time() - start_time:.2f}s] Thinning sites: keeping ~1/{step} rows (offset={offset}).")

        lf = (
            lf.with_row_index("row")
              .filter(((pl.col("row") + offset) % step) == 0)
              .drop("row")
        )

    # Write the header correctly (with repeated sample names for each genotype likelihood column)
    if args.verbose:
        print(f"[TIME: {time.time() - start_time:.2f}s] Writing output file...")

    
    if not args.output_file.endswith('.gz'):
        raise ValueError("Output file must end with .gz.")
    header_line = '\t'.join(beagle_columns.repeated_cols()) + '\n'

    out_path = args.output_file
    out_dir = os.path.dirname(os.path.abspath(out_path)) or "."
    tmp_body_path = None
    try:
        tmp_fh = tempfile.NamedTemporaryFile(mode="w", delete=False, dir=out_dir, suffix=".tsv")
        tmp_body_path = tmp_fh.name
        tmp_fh.close()

        lf.sink_csv(tmp_body_path, separator='\t', include_header=False)

        with gzip.open(out_path, 'wt') as out_fh:
            out_fh.write(header_line)
            with open(tmp_body_path, 'rt') as body_fh:
                shutil.copyfileobj(body_fh, out_fh)
    finally:
        if tmp_body_path and os.path.exists(tmp_body_path):
            os.remove(tmp_body_path)
    
    if args.verbose:
        print(f"[TIME: {time.time() - start_time:.2f}s] Wrote output to {out_path}.")
        n_rows = lf.select(pl.len()).collect().item()
        print(f"[TIME: {time.time() - start_time:.2f}s] Total of {n_rows} rows written to {out_path}.")

if __name__ == '__main__':
    main()