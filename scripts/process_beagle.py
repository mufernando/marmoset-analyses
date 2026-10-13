import argparse
import gzip
import os
import shlex
import shutil
import subprocess
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass

# Row selection is done line-wise (gawk) rather than by parsing the genotype
# likelihood columns: the beagle files are hundreds of GB and none of the
# filters here depend on the likelihood values themselves.
AWK_MAF_THIN = r'''
# First file: the .mafs.gz companion, one row per site in the same order as the
# beagle body. Mark the sites that pass the MAF cutoff, thinned to every step-th.
NR==FNR { if (FNR>1 && $mafcol+0 >= minmaf) { n++; if ((n-1+offset) % step == 0) keep[FNR-1] } next }
# Second file: the beagle body, printed verbatim for the marked sites.
FNR>1 && ((FNR-1) in keep) { k++; print }
END { print k+0 > cntfile }
'''

AWK_THIN_ONLY = r'''
FNR>1 && ((FNR-2+offset) % step == 0) { k++; print }
END { print k+0 > cntfile }
'''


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


def get_maf_column(mafs_file: str) -> int:
    """1-based index of the minor allele frequency column of an angsd .mafs file."""
    header = get_colnames_from_file(mafs_file)
    for name in ("knownEM", "unknownEM", "pK-EM", "phat"):
        if name in header:
            return header.index(name) + 1
    raise ValueError(f"Could not find a minor allele frequency column in {mafs_file} (header: {header}).")


def cut_fields(beagle_columns: BeagleColumns, subset: BeagleColumns) -> str:
    """`cut -f` field list keeping marker/allele1/allele2 and the 3 columns of each kept sample."""
    index = {name: i for i, name in enumerate(beagle_columns.names)}
    fields = [1, 2, 3]
    for name in subset.names:
        start = 4 + 3 * index[name]
        fields += [start, start + 1, start + 2]
    return ",".join(str(f) for f in fields)


def decompress(path: str) -> str:
    reader = "pigz -dc" if str(path).endswith(".gz") else "cat"
    return f"{reader} {shlex.quote(path)}"


def main():
    start_time = time.time()
    parser = argparse.ArgumentParser(description='Manipulates BEAGLE genotype likelihood files. Rename samples, subset samples, filter on MAF, and thin sites.')
    parser.add_argument('output_file', type=str, help='Processed BEAGLE output file')
    parser.add_argument('beagle_files', type=str, nargs='+', help='Genotype likelihood files from Beagle. If more than one file is given, they will be concatenated and processed together (assuming the samples are in the same order in each file).')
    parser.add_argument('--rename_samples', type=str, help='File containing new sample names. Expects a file with one column of new sample names, as the same order as the samples in the BEAGLE file.')
    parser.add_argument('--subset_samples', type=str, help='File containing subset samples to include in the output. Expects a file with one column of sample names (as they appear in the header of the BEAGLE file).')
    parser.add_argument('--min_maf', type=float, default=0.0, help='Drop sites whose minor allele frequency is below this. Requires --mafs_files. Default: 0.0 (no filtering).')
    parser.add_argument('--mafs_files', type=str, nargs='+', help='The .mafs.gz files angsd wrote alongside the BEAGLE files, in the same order. Their rows must line up one-to-one with the BEAGLE rows.')
    parser.add_argument('--thin_proportion', type=float, default=1.0, help='Proportion of sites to thin, applied after --min_maf. Default: 1.0 (no thinning).')
    parser.add_argument('--random_seed', type=int, default=None, help='Random seed for thinning. Default: None (no random seed).')
    parser.add_argument('--jobs', type=int, default=4, help='Number of input files to select from concurrently. Default: 4.')
    parser.add_argument('--threads', type=int, default=4, help='Total threads used to compress the output, split across --jobs. Default: 4.')
    parser.add_argument('--verbose', action='store_true', help='Print verbose output.')
    args = parser.parse_args()

    if args.verbose:
        print(f"Processing BEAGLE files...")
        print(f"\tInput files: {args.beagle_files}")
        print(f"\tOutput file: {args.output_file}")
        print(f"\tRename samples: {args.rename_samples}")
        print(f"\tSubset samples: {args.subset_samples}")
        print(f"\tMin MAF: {args.min_maf}")
        print(f"\tMafs files: {args.mafs_files}")
        print(f"\tThin proportion: {args.thin_proportion}")
        print(f"\tRandom seed: {args.random_seed}")
        print(f"\tVerbose: {args.verbose}")

    if not args.output_file.endswith('.gz'):
        raise ValueError("Output file must end with .gz.")

    input_files = args.beagle_files

    if args.min_maf > 0:
        if not args.mafs_files:
            raise ValueError("--min_maf requires --mafs_files.")
        if len(args.mafs_files) != len(input_files):
            raise ValueError("--mafs_files must give one .mafs file per BEAGLE file, in the same order.")
    mafs_files = args.mafs_files if args.min_maf > 0 else [None] * len(input_files)

    if not (0.0 < args.thin_proportion <= 1.0):
        raise ValueError("--thin_proportion must be in (0, 1].")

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

    field_list = None
    if args.subset_samples:
        subset_columns = BeagleColumns.from_sample_file(args.subset_samples)
        if not set(subset_columns.names).issubset(beagle_columns.names):
            raise ValueError("The number of new sample names must be less than or equal to the number of original sample names.")
        if args.verbose:
            print(f"[TIME: {time.time() - start_time:.2f}s] Subsetting samples to {len(subset_columns.names)} samples.")
        field_list = cut_fields(beagle_columns, subset_columns)
        beagle_columns = subset_columns

    # Deterministic, order-preserving thinning: keep every step-th of the sites
    # that survived the MAF filter. thin_proportion=0.1 -> step=10 -> keep ~10%.
    step = max(1, int(round(1.0 / args.thin_proportion)))
    offset = (args.random_seed or 0) % step
    if args.verbose and step > 1:
        print(f"[TIME: {time.time() - start_time:.2f}s] Thinning sites: keeping ~1/{step} rows (offset={offset}).")

    header_line = '\t'.join(beagle_columns.repeated_cols()) + '\n'

    tmp_dir = tempfile.mkdtemp(prefix="process_beagle_", dir=os.path.dirname(os.path.abspath(args.output_file)))
    prog_path = os.path.join(tmp_dir, "select.awk")
    with open(prog_path, "w") as fh:
        fh.write(AWK_MAF_THIN if args.min_maf > 0 else AWK_THIN_ONLY)

    jobs = max(1, min(args.jobs, len(input_files)))
    pigz_threads = max(1, args.threads // jobs)

    def select(i, beagle_file, mafs_file):
        """Selected rows of one input, gzipped into its own part file."""
        part_path = os.path.join(tmp_dir, f"part_{i:04d}.gz")
        cnt_path = os.path.join(tmp_dir, f"count_{i:04d}.txt")
        awk = (
            f"gawk -F'\\t' -v step={step} -v offset={offset} "
            f"-v cntfile={shlex.quote(cnt_path)} "
        )
        if mafs_file is not None:
            awk += (
                f"-v minmaf={args.min_maf} -v mafcol={get_maf_column(mafs_file)} "
                f"-f {shlex.quote(prog_path)} <({decompress(mafs_file)}) <({decompress(beagle_file)})"
            )
        else:
            awk += f"-f {shlex.quote(prog_path)} <({decompress(beagle_file)})"
        pipeline = awk if field_list is None else f"{awk} | cut -f{field_list}"
        pipeline += f" | pigz -p {pigz_threads}"

        if args.verbose:
            print(f"[TIME: {time.time() - start_time:.2f}s] Selecting sites from {beagle_file}...", flush=True)
        with open(part_path, "wb") as part_fh:
            subprocess.run(["bash", "-c", f"set -o pipefail; {pipeline}"], stdout=part_fh, check=True)
        with open(cnt_path) as fh:
            kept = int(fh.read().strip())
        if args.verbose:
            print(f"[TIME: {time.time() - start_time:.2f}s] Kept {kept} sites from {beagle_file}.", flush=True)
        return part_path, kept

    total_rows = 0
    try:
        if args.verbose:
            print(f"[TIME: {time.time() - start_time:.2f}s] Selecting from {len(input_files)} files, {jobs} at a time ({pigz_threads} compression threads each).", flush=True)
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            results = list(pool.map(lambda a: select(*a),
                                    [(i, b, m) for i, (b, m) in enumerate(zip(input_files, mafs_files))]))

        # gzip members concatenate, so the parts are appended in input order behind
        # a gzipped header to make one valid .gz.
        with open(args.output_file, "wb") as out_fh:
            with gzip.open(out_fh, "wt") as header_fh:
                header_fh.write(header_line)
            for part_path, kept in results:
                total_rows += kept
                with open(part_path, "rb") as part_fh:
                    shutil.copyfileobj(part_fh, out_fh)
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)

    if args.verbose:
        print(f"[TIME: {time.time() - start_time:.2f}s] Wrote {total_rows} rows to {args.output_file}.")


if __name__ == '__main__':
    main()
