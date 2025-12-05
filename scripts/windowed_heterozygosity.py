import argparse
from collections import defaultdict
from cyvcf2 import VCF
import numpy as np
import ray

def find_window_indices(pos, windows):
    return [i for i, (start, end) in enumerate(windows) if start <= pos < end]

@ray.remote
def process_chunk(chunk_str, vcf_file, windows, samples, min_depth, min_mac=0):
    vcf_reader = VCF(vcf_file)
    chunk_vcf = vcf_reader(chunk_str)
    het_counts = {sample: defaultdict(int) for sample in samples}
    total_het_counts_0 = {sample: 0 for sample in samples}
    total_het_counts_1 = {sample: 0 for sample in samples}

    for variant in chunk_vcf:
        gts = variant.gt_types
        depths = variant.format('DP')
        ac = variant.INFO.get('AC', 0)
        an = variant.INFO.get('AN', 0)
        if isinstance(ac, tuple):
            ac = ac[0] # dealing with multiallelic sites, MAC filter is applied on the first allele
        mac = min([ac, an-ac])
        for i, sample in enumerate(samples):
            if gts[i] == 1 and depths[i] >= min_depth:
                for window_index in find_window_indices(variant.POS, windows):
                    het_counts[sample][window_index] += 1
                total_het_counts_0[sample] += 1
                if mac > 8:
                    total_het_counts_1[sample] += 1
    
    return het_counts, total_het_counts_0, total_het_counts_1

def compute_windowed_heterozygosity(vcf_file, chrom, window_size, step_size, out_file1, out_file2, bed_file, min_depth, num_cpus):
    vcf_reader = VCF(vcf_file)
    
    samples = vcf_reader.samples
    print(samples)
    
    idx = np.where(np.array(vcf_reader.seqnames) == chrom)[0][0]
    first_pos = 1
    print(idx)
    last_pos = vcf_reader.seqlens[idx]

    windows = []
    if window_size == -1:
        windows = [(first_pos, last_pos)]
    else:
        for start in range(first_pos, last_pos + 1, step_size):
            end = min(start + window_size, last_pos)  # Ensure the last window doesn't exceed end
            windows.append((start, end))
            if end == last_pos:
                break
    
    if len(windows) > 0:
        print(f"Number of windows: {len(windows)}")
        print(f"First window: {windows[0]}")
        print(f"Last window: {windows[-1]}")
    else:
        print("No windows created. Check your input data and window/step sizes.")
    
    het_counts = {sample: defaultdict(int) for sample in samples}
    total_het_counts_0 = {sample: 0 for sample in samples}
    total_het_counts_1 = {sample: 0 for sample in samples}

    vcf_reader = VCF(vcf_file)
    
    chunk_size = 10_000_000
    chunk_windows = []
    for start in range(first_pos, last_pos + 1, chunk_size):
        end = min(start + chunk_size, last_pos)
        chunk_windows.append((start, end))
        if end == last_pos:
            break
    print(chunk_windows)
    chunks_str  = [f"{chrom}:{start}-{end}" for start, end in chunk_windows]
    

    # Process each chunk in parallel
    ray.init(num_cpus=num_cpus)
    futures = [process_chunk.remote(chunk_str, vcf_file, windows, samples, min_depth) for chunk_str in chunks_str]
    results = ray.get(futures)
    ray.shutdown()

    for chunk_het_counts, chunk_total_het_counts0, chunk_total_het_counts1 in results:
        for sample in samples:
            for window_index, count in chunk_het_counts[sample].items():
                het_counts[sample][window_index] += count
            total_het_counts_0[sample] += chunk_total_het_counts0[sample]
            total_het_counts_1[sample] += chunk_total_het_counts1[sample]

    with open(out_file1, 'w') as f:
        f.write("Sample\tChrom\tWindow_Start\tWindow_End\tHeterozygous_Count\n")
        for sample in samples:
            for i, (window_start, window_end) in enumerate(windows):
                count = het_counts[sample][i]
                f.write(f"{sample}\t{chrom}\t{window_start}\t{window_end}\t{count}\n")

    with open(out_file2, 'w') as f:
        f.write("Sample\tChrom\tTotal_Hets_0\tTotal_Hets_1\n")
        for sample, count in total_het_counts_0.items():
            f.write(f"{sample}\t{chrom}\t{count}\t{total_het_counts_1[sample]}\n")
    with open(bed_file, 'w') as f:
        for i, (window_start, window_end) in enumerate(windows):
            f.write(f"{chrom}\t{window_start - 1}\t{window_end - 1}\n")

def main():
    parser = argparse.ArgumentParser(description="Compute windowed heterozygosity from a VCF file. Assumes ONE CHROMOSOME per VCF file.")
    parser.add_argument("vcf_file", help="Path to the input VCF file")
    parser.add_argument("out_file1", help="Path to the output file with the windowed heterozygosity")
    parser.add_argument("out_file2", help="Path to the output file with the total number of heterozygous sites")
    parser.add_argument("bed_file", help="Path to the output BED file with windows")
    parser.add_argument("chrom", type=str, help="Chromosome to analyze")
    parser.add_argument("--window_size", type=int, help="Size of the window in base pairs", default=-1)
    parser.add_argument("--step_size", type=int, help="Step size for sliding windows", default=1_000_000)
    parser.add_argument("--min_depth", type=int, help="Minimum depth to include a variant", default=5)
    parser.add_argument("--num_cpus", type=int, help="Number of CPUs to use", default=6)
    args = parser.parse_args()

    compute_windowed_heterozygosity(args.vcf_file, args.chrom, args.window_size, args.step_size, 
                                    args.out_file1, args.out_file2, args.bed_file, args.min_depth, args.num_cpus)

if __name__ == "__main__":
    main()