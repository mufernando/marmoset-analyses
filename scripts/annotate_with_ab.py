from cyvcf2 import VCF, Writer
import numpy as np
import math
from scipy import stats
import argparse
from functools import lru_cache

@lru_cache(maxsize=200000)
def _phred_from_n_k(n, k, alpha=10, beta=10):
    n = int(n)
    k = int(k)
    if n <= 0:
        return 0
    k = max(0, min(k, n))
    m = min(k, n - k)  # symmetry around 0.5

    dist = stats.betabinom(n, alpha, beta)
    # two-sided tails: P(X <= m) + P(X >= n-m)
    p_value = float(dist.cdf(m) + dist.sf(n - m - 1))
    p_value = min(max(p_value, 0.0), 1.0)

    if p_value > 0:
        return min(99, round(-10 * math.log10(p_value)))
    return 99

def calculate_betabinom_pvalue(total_alt_depth, total_depth, alpha=10, beta=10):
    return _phred_from_n_k(int(total_depth), int(total_alt_depth), alpha, beta)

def _append_filter(record, new_filter):
    current = record.FILTER
    if current in (None, ".", "PASS", ""):
        record.FILTER = new_filter
        return

    existing = set(current.split(";"))
    if new_filter not in existing:
        existing.add(new_filter)
        record.FILTER = ";".join(sorted(existing))

def annotate_vcf(input_vcf, output_vcf, fail_threshold=15, samples_to_ignore=None):
    total_fail = 0
    vcf_in = VCF(input_vcf)

    ignore_mask = np.zeros(len(vcf_in.samples), dtype=bool)
    excluded_label = "none"
    if samples_to_ignore:
        with open(samples_to_ignore) as f:
            samples_to_skip = {line.strip() for line in f if line.strip()}
        excluded_label = samples_to_ignore
        for i, sample in enumerate(vcf_in.samples):
            if sample in samples_to_skip:
                ignore_mask[i] = True

    vcf_in.add_info_to_header({
        "ID": "Excess_AB",
        "Description": f"Phred-scaled p-value for allele balance deviation (across heterozygous samples; excluded list: {excluded_label})",
        "Type": "Integer",
        "Number": "1",
    })

    vcf_in.add_filter_to_header({
        "ID": "ExtremeAB",
        "Description": f"Extreme allele balance deviation (Excess_AB > {fail_threshold})",
    })

    vcf_out = Writer(output_vcf, vcf_in)
    # Do not call write_header(); cyvcf2 Writer handles this.

    for record in vcf_in:
        gt_types = np.asarray(record.gt_types)  # 1 == HET in cyvcf2
        het_mask = (gt_types == 1)
        if ignore_mask.any():
            het_mask &= ~ignore_mask

        if not np.any(het_mask):
            record.INFO["Excess_AB"] = 0
            vcf_out.write_record(record)
            continue

        depths = np.asarray(record.gt_depths, dtype=float)
        alts = np.asarray(record.gt_alt_depths, dtype=float)

        valid = het_mask & np.isfinite(depths) & np.isfinite(alts) & (depths > 0) & (alts >= 0)
        if not np.any(valid):
            record.INFO["Excess_AB"] = 0
            vcf_out.write_record(record)
            continue

        total_depth = int(depths[valid].sum())
        total_alt_depth = int(alts[valid].sum())

        phred = calculate_betabinom_pvalue(total_alt_depth, total_depth)
        record.INFO["Excess_AB"] = phred
        if phred > fail_threshold:
            _append_filter(record, "ExtremeAB")
            total_fail += 1

        vcf_out.write_record(record)

    vcf_in.close()
    vcf_out.close()
    return total_fail

def main():
    parser = argparse.ArgumentParser(description='Annotate VCF with allelic balance statistics')
    parser.add_argument('input_vcf', help='Input VCF file')
    parser.add_argument('output_vcf', help='Output VCF file')
    parser.add_argument('--fail_threshold', type=int, default=15, help='Threshold for failing sites')
    parser.add_argument('--samples_to_ignore', help='File containing sample names to ignore (one per line)')
    args = parser.parse_args()

    total_fail = annotate_vcf(
        args.input_vcf, 
        args.output_vcf, 
        fail_threshold=args.fail_threshold,
        samples_to_ignore=args.samples_to_ignore
    )
    print(f"Total sites failed: {total_fail}")

if __name__ == '__main__':
    main()