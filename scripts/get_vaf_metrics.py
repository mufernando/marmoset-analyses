import argparse
from cyvcf2 import VCF
import numpy as np
from tqdm import tqdm

def process_samples(vcf_file, vaf_bins):
    vcf = VCF(vcf_file)
    sample_names = vcf.samples
    vaf_counts_all = {sample: np.zeros(len(vaf_bins) - 1, dtype=int) for sample in sample_names}
    vaf_counts_dp5 = {sample: np.zeros(len(vaf_bins) - 1, dtype=int) for sample in sample_names}
    vaf_counts_dp10 = {sample: np.zeros(len(vaf_bins) - 1, dtype=int) for sample in sample_names}

    for variant in tqdm(vcf, desc="Processing variants"):
        for sample_index, sample_name in enumerate(sample_names):
            gt = variant.genotypes[sample_index]
            if gt[0] != gt[1] and gt[0] != -1 and gt[1] != -1:  # Check for heterozygous
                ad = variant.format('AD')[sample_index]
                dp = sum(ad)
                if dp == 0:
                    continue  # Avoid division by zero
                vaf = ad[1] / dp
                vaf = min(vaf, 0.9999)  # Ensure vaf is within [0, 1)
                bin_index = np.digitize(vaf, vaf_bins) - 1

                # Count for all variants
                vaf_counts_all[sample_name][bin_index] += 1

                # Count for variants with DP > 5
                if dp > 5:
                    vaf_counts_dp5[sample_name][bin_index] += 1

                # Count for variants with DP > 10
                if dp > 10:
                    vaf_counts_dp10[sample_name][bin_index] += 1

    return sample_names, vaf_counts_all, vaf_counts_dp5, vaf_counts_dp10

def main(vcf_file, output_file, chrom):
    vaf_bins = np.arange(0, 1.01, 0.1)  # Adjust bins to include 1.0 as an exclusive upper bound

    sample_names, vaf_counts_all, vaf_counts_dp5, vaf_counts_dp10 = process_samples(vcf_file, vaf_bins)

    with open(output_file, 'w') as f:
        header = "sample\tfiltering\t" + "\t".join([f"{vaf_bins[i]:.1f}-{vaf_bins[i+1]:.1f}" for i in range(len(vaf_bins)-1)]) + "\tchrom"
        f.write(header + "\n")
        for sample_name in sample_names:
            f.write(f"{sample_name}\tall\t" + "\t".join(map(str, vaf_counts_all[sample_name])) + f"\t{chrom}\n")
            f.write(f"{sample_name}\tDP>5\t" + "\t".join(map(str, vaf_counts_dp5[sample_name])) + f"\t{chrom}\n")
            f.write(f"{sample_name}\tDP>10\t" + "\t".join(map(str, vaf_counts_dp10[sample_name])) + f"\t{chrom}\n")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Count heterozygous sites in VAF bins for each sample with different DP thresholds.")
    parser.add_argument("vcf_file", help="Input VCF file")
    parser.add_argument("output_file", help="Output tsv file")
    parser.add_argument("--chrom", default="all", help="Chromosome to process")

    args = parser.parse_args()
    main(args.vcf_file, args.output_file, args.chrom)